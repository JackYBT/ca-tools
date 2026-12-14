// fps_v2.cpp:
//   Round-2 Upgraded Fuse-Patch Staircase Engine for t in {4, 5, 6}, AG(t-1, q) & PG(t-1, q),
//   q in {3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25}.
//   Built on the previous round's fuse_patch_staircase.cpp with major Round-2 upgrades:
//     1. Fast Patch-Tabu Compressor (1-cell Hamming-1 tabu row-deletion over ONLY the U uncovered t-sets)
//     2. Simultaneous Multi-Fusion output (e.g., v_list = "7,6" or "16,15,14") with automatic zero-row drop on v < q
//     3. Stronger Stage-3 Coordinate-Descent Column Extension (higher n_tm1 cap, more passes/restarts)
//     4. Exact per-(t,k,v) effective bound lookup (--bounds) + --save-cphf / --load-cphf support
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 fps_v2.cpp -o fps_v2
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; s = x;
        return x * 0x2545F4914F6CDD1DULL;
    }
    inline uint32_t rand_int(uint32_t n) { return (uint32_t)(next() % n); }
    inline double rand_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

struct GF {
    int q;
    uint8_t add[32][32], sub[32][32], mul[32][32], inv[32];
    void init(int q_) {
        q = q_;
        for (int i = 0; i < 32; ++i) { inv[i] = 0; for (int j = 0; j < 32; ++j) add[i][j] = sub[i][j] = mul[i][j] = 0; }
        if (q == 2 || q == 3 || q == 5 || q == 7 || q == 11 || q == 13 || q == 17 || q == 19 || q == 23) {
            for (int a = 0; a < q; ++a)
                for (int b = 0; b < q; ++b) {
                    add[a][b] = (uint8_t)((a + b) % q);
                    sub[a][b] = (uint8_t)((a - b + q) % q);
                    mul[a][b] = (uint8_t)((a * b) % q);
                }
        } else {
            int p = 2, m = 2; std::vector<int> poly;
            if (q == 4) { p = 2; m = 2; poly = {1, 1, 1}; }
            else if (q == 8) { p = 2; m = 3; poly = {1, 1, 0, 1}; }
            else if (q == 9) { p = 3; m = 2; poly = {1, 0, 1}; }
            else if (q == 16) { p = 2; m = 4; poly = {1, 1, 0, 0, 1}; }
            else if (q == 25) { p = 5; m = 2; poly = {2, 0, 1}; }
            else { fprintf(stderr, "Unsupported q=%d\n", q); exit(1); }
            auto to_v = [&](int x) { std::vector<int> v(m); for (int i = 0; i < m; ++i) { v[i] = x % p; x /= p; } return v; };
            auto from_v = [&](const std::vector<int>& v) { int x = 0; for (int i = m - 1; i >= 0; --i) x = x * p + v[i]; return x; };
            std::vector<std::vector<int>> vs(q);
            for (int i = 0; i < q; ++i) vs[i] = to_v(i);
            for (int i = 0; i < q; ++i)
                for (int j = 0; j < q; ++j) {
                    std::vector<int> s(m), d(m);
                    for (int k = 0; k < m; ++k) { s[k] = (vs[i][k] + vs[j][k]) % p; d[k] = (vs[i][k] - vs[j][k] + p) % p; }
                    add[i][j] = (uint8_t)from_v(s); sub[i][j] = (uint8_t)from_v(d);
                    std::vector<int> pr(2 * m, 0);
                    for (int a = 0; a < m; ++a) for (int b = 0; b < m; ++b) pr[a + b] = (pr[a + b] + vs[i][a] * vs[j][b]) % p;
                    for (int deg = 2 * m - 1; deg >= m; --deg) {
                        int c = pr[deg];
                        if (c) for (int k = 0; k <= m; ++k) pr[deg - m + k] = (pr[deg - m + k] - c * poly[k] % p + p) % p;
                    }
                    pr.resize(m); mul[i][j] = (uint8_t)from_v(pr);
                }
        }
        for (int a = 1; a < q; ++a) {
            for (int b = 1; b < q; ++b) if (mul[a][b] == 1) { inv[a] = (uint8_t)b; break; }
            assert(inv[a] != 0);
        }
    }
};

struct HP { uint8_t h[6]; uint8_t rhs; uint8_t dead; };
using Vec6 = std::array<uint8_t, 6>;

struct Space {
    GF gf;
    bool is_proj;
    int t, q, dim, L, P;
    std::vector<Vec6> pts;

    void poly_mul(int deg_p, const uint8_t* a, const uint8_t* b, const uint8_t* c, uint8_t* out) const {
        uint8_t pr[12] = {0};
        for (int i = 0; i < deg_p; ++i)
            for (int j = 0; j < deg_p; ++j)
                pr[i + j] = gf.add[pr[i + j]][gf.mul[a[i]][b[j]]];
        for (int deg = 2 * deg_p - 2; deg >= deg_p; --deg) {
            uint8_t cf = pr[deg]; if (!cf) continue;
            for (int k = 0; k < deg_p; ++k) pr[deg - deg_p + k] = gf.sub[pr[deg - deg_p + k]][gf.mul[cf][c[k]]];
        }
        for (int i = 0; i < deg_p; ++i) out[i] = pr[i];
    }

    void poly_pow_x(int deg_p, uint64_t exp, const uint8_t* c, uint8_t* out) const {
        uint8_t base[6] = {0}, res[6] = {0}, tmp[6] = {0};
        res[0] = 1; base[1] = 1;
        while (exp > 0) {
            if (exp & 1) { poly_mul(deg_p, res, base, c, tmp); for (int i = 0; i < deg_p; ++i) res[i] = tmp[i]; }
            poly_mul(deg_p, base, base, c, tmp); for (int i = 0; i < deg_p; ++i) base[i] = tmp[i];
            exp >>= 1;
        }
        for (int i = 0; i < deg_p; ++i) out[i] = res[i];
    }

    void init(bool proj_, int t_, int q_) {
        is_proj = proj_; t = t_; q = q_; dim = is_proj ? t : (t - 1);
        gf.init(q);
        uint64_t qd = 1; for (int i = 0; i < dim; ++i) qd *= q;
        uint64_t ord = qd - 1;
        L = is_proj ? (int)(ord / (q - 1)) : (int)ord;
        P = is_proj ? L : (L + 1);

        std::vector<uint64_t> primes;
        {
            uint64_t tmp = ord;
            for (uint64_t p = 2; p * p <= tmp; ++p)
                if (tmp % p == 0) { primes.push_back(p); while (tmp % p == 0) tmp /= p; }
            if (tmp > 1) primes.push_back(tmp);
        }
        RNG rng(135792468ULL + t * 1000 + q * 13 + (is_proj ? 1 : 0));
        uint8_t c[6] = {0}, out[6] = {0}; bool ok = false;
        for (int tr = 0; tr < 300000 && !ok; ++tr) {
            c[0] = (uint8_t)(1 + rng.rand_int(q - 1));
            for (int i = 1; i < dim; ++i) c[i] = (uint8_t)rng.rand_int(q);
            poly_pow_x(dim, ord, c, out);
            bool is1 = (out[0] == 1); for (int i = 1; i < dim; ++i) if (out[i]) is1 = false;
            if (!is1) continue;
            bool prim = true;
            for (uint64_t p : primes) {
                poly_pow_x(dim, ord / p, c, out);
                bool eq1 = (out[0] == 1); for (int i = 1; i < dim; ++i) if (out[i]) eq1 = false;
                if (eq1) { prim = false; break; }
            }
            if (prim) ok = true;
        }
        assert(ok);
        pts.resize(P);
        uint8_t v[6] = {0}; v[0] = 1;
        for (int i = 0; i < L; ++i) {
            for (int j = 0; j < dim; ++j) pts[i][j] = v[j];
            for (int j = dim; j < 6; ++j) pts[i][j] = 0;
            uint8_t top = v[dim - 1], nv[6];
            nv[0] = gf.sub[0][gf.mul[c[0]][top]];
            for (int j = 1; j < dim; ++j) nv[j] = gf.sub[v[j - 1]][gf.mul[c[j]][top]];
            for (int j = 0; j < dim; ++j) v[j] = nv[j];
        }
        if (!is_proj) pts[L] = {0, 0, 0, 0, 0, 0};
    }

    inline HP hyperplane(const int* ids) const {
        HP hp{}; hp.dead = 0; hp.rhs = 0;
        for (int i = 0; i < t - 1; ++i)
            for (int j = i + 1; j < t - 1; ++j)
                if (ids[i] == ids[j]) { hp.dead = 1; return hp; }
        if (!is_proj && t == 4) {
            const auto& A = pts[ids[0]]; const auto& B = pts[ids[1]]; const auto& C = pts[ids[2]];
            uint8_t u0 = gf.sub[B[0]][A[0]], u1 = gf.sub[B[1]][A[1]], u2 = gf.sub[B[2]][A[2]];
            uint8_t v0 = gf.sub[C[0]][A[0]], v1 = gf.sub[C[1]][A[1]], v2 = gf.sub[C[2]][A[2]];
            uint8_t n0 = gf.sub[gf.mul[u1][v2]][gf.mul[u2][v1]];
            uint8_t n1 = gf.sub[gf.mul[u2][v0]][gf.mul[u0][v2]];
            uint8_t n2 = gf.sub[gf.mul[u0][v1]][gf.mul[u1][v0]];
            if ((n0 | n1 | n2) == 0) { hp.dead = 1; return hp; }
            hp.h[0] = n0; hp.h[1] = n1; hp.h[2] = n2;
            hp.rhs = gf.add[gf.add[gf.mul[n0][A[0]]][gf.mul[n1][A[1]]]][gf.mul[n2][A[2]]];
            return hp;
        }
        int R = is_proj ? (t - 1) : (t - 2);
        uint8_t M[6][6];
        if (is_proj) {
            for (int r = 0; r < R; ++r) for (int c = 0; c < dim; ++c) M[r][c] = pts[ids[r]][c];
        } else {
            const auto& p0 = pts[ids[0]];
            for (int r = 0; r < R; ++r) for (int c = 0; c < dim; ++c) M[r][c] = gf.sub[pts[ids[r + 1]][c]][p0[c]];
        }
        int piv_col[6]; int pr_row = 0;
        for (int c = 0; c < dim && pr_row < R; ++c) {
            int fnd = -1;
            for (int r = pr_row; r < R; ++r) if (M[r][c]) { fnd = r; break; }
            if (fnd < 0) continue;
            if (fnd != pr_row) for (int j = c; j < dim; ++j) std::swap(M[fnd][j], M[pr_row][j]);
            uint8_t iv = gf.inv[M[pr_row][c]];
            for (int j = c; j < dim; ++j) M[pr_row][j] = gf.mul[M[pr_row][j]][iv];
            for (int r = 0; r < R; ++r) {
                if (r == pr_row || !M[r][c]) continue;
                uint8_t f = M[r][c];
                for (int j = c; j < dim; ++j) M[r][j] = gf.sub[M[r][j]][gf.mul[f][M[pr_row][j]]];
            }
            piv_col[pr_row++] = c;
        }
        if (pr_row < R) { hp.dead = 1; return hp; }
        bool is_piv[6] = {false,false,false,false,false,false};
        for (int r = 0; r < R; ++r) is_piv[piv_col[r]] = true;
        int fc = -1;
        for (int c = 0; c < dim; ++c) if (!is_piv[c]) { fc = c; break; }
        if (fc < 0) { hp.dead = 1; return hp; }
        hp.h[fc] = 1;
        for (int r = 0; r < R; ++r) hp.h[piv_col[r]] = gf.sub[0][M[r][fc]];
        if (!is_proj) {
            uint8_t rhs = 0;
            const auto& p0 = pts[ids[0]];
            for (int c = 0; c < dim; ++c) rhs = gf.add[rhs][gf.mul[hp.h[c]][p0[c]]];
            hp.rhs = rhs;
        }
        return hp;
    }

    inline bool covers_hp(const HP& hp, int pt_id) const {
        if (hp.dead) return false;
        const auto& pt = pts[pt_id];
        uint8_t s = 0;
        for (int c = 0; c < dim; ++c) s = gf.add[s][gf.mul[hp.h[c]][pt[c]]];
        return s != hp.rhs;
    }

    inline bool covers(const int* ids) const {
        return covers_hp(hyperplane(ids), ids[t - 1]);
    }
};

struct CycT { uint8_t b[6], j[6]; };
struct TSet { uint16_t c[6]; };

int expand_space(const Space& sp, const std::vector<std::vector<int>>& M, int nrows, int k,
                 std::vector<std::vector<uint8_t>>& rows_out) {
    int q = sp.q, t = sp.t;
    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    rows_out.clear();
    if (!sp.is_proj) {
        rows_out.reserve((size_t)nrows * (qt - q) + q);
        for (int x0 = 0; x0 < q; ++x0) rows_out.emplace_back(k, (uint8_t)x0);
        int Psub = qt / q;
        for (int r = 0; r < nrows; ++r)
            for (int xi = 1; xi < Psub; ++xi) {
                uint8_t xv[6]; int tmp = xi;
                for (int d = 0; d < t - 1; ++d) { xv[d] = (uint8_t)(tmp % q); tmp /= q; }
                std::vector<uint8_t> base(k, 0);
                for (int c = 0; c < k; ++c) {
                    const auto& pt = sp.pts[M[r][c]];
                    uint8_t s = 0; for (int d = 0; d < t - 1; ++d) s = sp.gf.add[s][sp.gf.mul[pt[d]][xv[d]]];
                    base[c] = s;
                }
                for (int x0 = 0; x0 < q; ++x0) {
                    std::vector<uint8_t> row(k);
                    for (int c = 0; c < k; ++c) row[c] = sp.gf.add[x0][base[c]];
                    rows_out.push_back(std::move(row));
                }
            }
        return (int)rows_out.size();
    } else {
        std::vector<int> miss_hp(nrows, -1);
        int n_aff = 0;
        for (int r = 0; r < nrows; ++r) {
            for (int y = 0; y < sp.L; ++y) {
                const auto& yv = sp.pts[y];
                bool ok = true;
                for (int c = 0; c < k; ++c) {
                    const auto& pv = sp.pts[M[r][c]];
                    uint8_t s = 0; for (int d = 0; d < t; ++d) s = sp.gf.add[s][sp.gf.mul[yv[d]][pv[d]]];
                    if (s == 0) { ok = false; break; }
                }
                if (ok) { miss_hp[r] = y; n_aff++; break; }
            }
        }
        if (n_aff >= 2) {
            for (int x0 = 0; x0 < q; ++x0) rows_out.emplace_back(k, (uint8_t)x0);
        } else {
            rows_out.emplace_back(k, 0);
        }
        int Psub = qt / q;
        for (int r = 0; r < nrows; ++r) {
            if (n_aff >= 2 && miss_hp[r] >= 0) {
                uint8_t Bmat[6][6] = {{0}};
                for (int j = 0; j < t; ++j) Bmat[0][j] = sp.pts[miss_hp[r]][j];
                int pc = 0; while (!Bmat[0][pc]) pc++;
                int br = 1; for (int j = 0; j < t; ++j) if (j != pc) Bmat[br++][j] = 1;
                std::vector<Vec6> rvecs(k);
                for (int c = 0; c < k; ++c) {
                    const auto& pv = sp.pts[M[r][c]];
                    uint8_t d0 = 0; for (int i = 0; i < t; ++i) d0 = sp.gf.add[d0][sp.gf.mul[pv[i]][Bmat[0][i]]];
                    uint8_t iv = sp.gf.inv[d0];
                    rvecs[c][0] = 1;
                    for (int b = 1; b < t; ++b) {
                        uint8_t db = 0; for (int i = 0; i < t; ++i) db = sp.gf.add[db][sp.gf.mul[pv[i]][Bmat[b][i]]];
                        rvecs[c][b] = sp.gf.mul[db][iv];
                    }
                }
                for (int xi = 1; xi < Psub; ++xi) {
                    uint8_t xv[6]; int tmp = xi;
                    for (int b = 1; b < t; ++b) { xv[b] = (uint8_t)(tmp % q); tmp /= q; }
                    std::vector<uint8_t> base(k, 0);
                    for (int c = 0; c < k; ++c) {
                        uint8_t s = 0; for (int b = 1; b < t; ++b) s = sp.gf.add[s][sp.gf.mul[rvecs[c][b]][xv[b]]];
                        base[c] = s;
                    }
                    for (int x0 = 0; x0 < q; ++x0) {
                        std::vector<uint8_t> row(k);
                        for (int c = 0; c < k; ++c) row[c] = sp.gf.add[x0][base[c]];
                        rows_out.push_back(std::move(row));
                    }
                }
            } else {
                for (int xi = 1; xi < qt; ++xi) {
                    uint8_t xv[6]; int tmp = xi;
                    for (int b = 0; b < t; ++b) { xv[b] = (uint8_t)(tmp % q); tmp /= q; }
                    std::vector<uint8_t> row(k);
                    for (int c = 0; c < k; ++c) {
                        const auto& pv = sp.pts[M[r][c]];
                        uint8_t s = 0; for (int b = 0; b < t; ++b) s = sp.gf.add[s][sp.gf.mul[pv[b]][xv[b]]];
                        row[c] = s;
                    }
                    rows_out.push_back(std::move(row));
                }
            }
        }
        return (int)rows_out.size();
    }
}

std::vector<std::vector<uint8_t>> fuse_rows(const std::vector<std::vector<uint8_t>>& in_rows, int k, int fuse_v, bool drop_all_zero) {
    std::vector<std::vector<uint8_t>> out;
    out.reserve(in_rows.size());
    for (const auto& r : in_rows) {
        std::vector<uint8_t> nr(k);
        bool all0 = true;
        for (int c = 0; c < k; ++c) {
            uint8_t val = (r[c] >= fuse_v) ? 0 : r[c];
            nr[c] = val;
            if (val != 0) all0 = false;
        }
        if (drop_all_zero && all0) continue;
        out.push_back(std::move(nr));
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// FAST PATCH-TABU COMPRESSOR:
// Shrinks patch rows by repeated min-unique-loss row deletion + 1-cell Hamming-1 tabu repair
// operating ONLY over the U uncovered t-sets and active columns!
void compress_patch_tabu(int t, int q, int k,
                         const std::vector<TSet>& ulist,
                         const std::vector<std::vector<uint32_t>>& miss_tups,
                         std::vector<std::vector<uint8_t>>& patch,
                         double comp_sec, uint64_t seed)
{
    int U = (int)ulist.size();
    int M = (int)patch.size();
    if (U == 0 || M <= 2 || comp_sec <= 0.0) return;

    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    int pow_q[7]; pow_q[0] = 1; for (int i = 1; i <= t; ++i) pow_q[i] = pow_q[i - 1] * q;

    // Memory guard: U * qt * 2 bytes <= 256 MB
    size_t tot_slots = (size_t)U * (size_t)qt;
    if (tot_slots * 2ULL > 256ULL * 1024 * 1024) return;

    // Build active column map
    std::vector<std::vector<std::pair<int, uint8_t>>> col_u(k);
    for (int ui = 0; ui < U; ++ui)
        for (int j = 0; j < t; ++j) col_u[ulist[ui].c[j]].push_back({ui, (uint8_t)j});

    // cov[ui * qt + code] = 65535 if already covered by base_rows, else count in patch (>= 1)
    std::vector<uint16_t> cov(tot_slots, 65535);
    int max_miss_one = 0;
    for (int ui = 0; ui < U; ++ui) {
        if ((int)miss_tups[ui].size() > max_miss_one) max_miss_one = (int)miss_tups[ui].size();
        for (uint32_t code : miss_tups[ui]) cov[(size_t)ui * qt + code] = 0;
    }
    if (M <= max_miss_one) return; // Already at exact single-t-set lower bound!

    for (int r = 0; r < M; ++r) {
        const auto& row = patch[r];
        for (int ui = 0; ui < U; ++ui) {
            const auto& u = ulist[ui];
            uint32_t code = 0;
            for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
            size_t sl = (size_t)ui * qt + code;
            if (cov[sl] < 65000) cov[sl]++;
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    RNG rng(seed + 0xA5A5A5A5ULL);

    std::vector<int> mpos(tot_slots, -1);
    std::vector<size_t> mlist; mlist.reserve(4096);
    auto add_m = [&](size_t s) { mpos[s] = (int)mlist.size(); mlist.push_back(s); };
    auto rem_m = [&](size_t s) {
        int p = mpos[s]; size_t last = mlist.back();
        mlist[p] = last; mpos[last] = p; mlist.pop_back(); mpos[s] = -1;
    };

    // Flatten patch into contiguous buffer for zero-malloc fast rollback!
    std::vector<uint8_t> flat((size_t)M * k);
    for (int r = 0; r < M; ++r) std::copy(patch[r].begin(), patch[r].end(), flat.begin() + (size_t)r * k);
    std::vector<uint8_t> cur((size_t)M * k);
    std::vector<uint16_t> ccov(tot_slots);

    // Persistent tabu table using epoch offsets (zero memset per deletion!)
    bool use_tabu = ((size_t)M * k * q <= 48ULL * 1024 * 1024);
    std::vector<uint32_t> tabu;
    if (use_tabu) tabu.assign((size_t)M * k * q, 0);
    uint32_t epoch = 1;

    int consec_fail = 0;
    while (M > max_miss_one && elapsed() < comp_sec && consec_fail < 3) {
        // Compute unique-loss per row
        int best_r = -1, best_loss = 1000000000, bcnt = 0;
        for (int r = 0; r < M; ++r) {
            int loss = 0;
            const uint8_t* row = &flat[(size_t)r * k];
            for (int ui = 0; ui < U; ++ui) {
                const auto& u = ulist[ui];
                uint32_t code = 0;
                for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
                if (cov[(size_t)ui * qt + code] == 1) {
                    loss++;
                    if (loss > best_loss) break;
                }
            }
            if (loss < best_loss) { best_loss = loss; best_r = r; bcnt = 1; if (loss == 0) break; }
            else if (loss == best_loss && rng.rand_int(++bcnt) == 0) best_r = r;
        }
        if (best_r < 0) break;

        if (best_loss == 0) {
            const uint8_t* row = &flat[(size_t)best_r * k];
            for (int ui = 0; ui < U; ++ui) {
                const auto& u = ulist[ui];
                uint32_t code = 0;
                for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
                size_t sl = (size_t)ui * qt + code;
                if (cov[sl] < 65000) cov[sl]--;
            }
            if (best_r != M - 1) std::copy(&flat[(size_t)(M - 1) * k], &flat[(size_t)M * k], &flat[(size_t)best_r * k]);
            M--;
            consec_fail = 0;
            continue;
        }

        // Fast flat copy for deletion attempt
        int Mc = M - 1;
        std::copy(flat.begin(), flat.begin() + (size_t)M * k, cur.begin());
        ccov = cov;
        {
            const uint8_t* row = &cur[(size_t)best_r * k];
            for (int ui = 0; ui < U; ++ui) {
                const auto& u = ulist[ui];
                uint32_t code = 0;
                for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
                size_t sl = (size_t)ui * qt + code;
                if (ccov[sl] < 65000) ccov[sl]--;
            }
            if (best_r != Mc) std::copy(&cur[(size_t)Mc * k], &cur[(size_t)M * k], &cur[(size_t)best_r * k]);
        }
        mlist.clear();
        for (int ui = 0; ui < U; ++ui) {
            for (uint32_t code : miss_tups[ui]) {
                size_t sl = (size_t)ui * qt + code;
                if (ccov[sl] == 0) add_m(sl);
                else mpos[sl] = -1;
            }
        }
        int n_miss = (int)mlist.size();
        int lbest = n_miss;

        double step_budget = std::min(comp_sec - elapsed(), std::max(0.06, comp_sec * 0.20));
        auto s0 = std::chrono::steady_clock::now();
        int no_imp = 0;
        int max_no_imp = (Mc <= 2000) ? 1200 : 400;
        uint32_t iter = 0;
        if (epoch > 3500000000U) { if (use_tabu) std::fill(tabu.begin(), tabu.end(), 0); epoch = 1; }
        uint32_t ep0 = epoch;
        std::vector<std::pair<int, int>> d1; d1.reserve(128);

        while (n_miss > 0 && no_imp < max_no_imp) {
            if ((iter & 31) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count() >= step_budget) break;
            }
            size_t slot = mlist[rng.rand_int((uint32_t)n_miss)];
            int pick_ui = (int)(slot / qt);
            uint32_t pick_code = (uint32_t)(slot % qt);
            const auto& pu = ulist[pick_ui];
            uint8_t want[6];
            { uint32_t tmp = pick_code; for (int j = t - 1; j >= 0; --j) { want[j] = (uint8_t)(tmp % q); tmp /= q; } }

            d1.clear();
            int step_r = (Mc <= 4096) ? 1 : ((Mc + 4095) / 4096);
            int r_off = (step_r > 1) ? (int)rng.rand_int(step_r) : 0;
            for (int r = r_off; r < Mc; r += step_r) {
                int diff = 0, dpos = -1;
                const uint8_t* row = &cur[(size_t)r * k];
                for (int j = 0; j < t; ++j) {
                    if (row[pu.c[j]] != want[j]) {
                        if (++diff > 1) break;
                        dpos = j;
                    }
                }
                if (diff == 1) d1.push_back({r, dpos});
            }

            int best_d = 1000000000, br = -1, bc = -1, bv = -1, cnt = 0;
            int all_d = 1000000000, ar = -1, ac = -1, av = -1, acnt = 0;
            if (d1.empty() || rng.rand_double() < 0.01) {
                br = (int)rng.rand_int(Mc);
                int j = (int)rng.rand_int(t);
                bc = pu.c[j];
                bv = want[j];
                if (cur[(size_t)br * k + bc] == bv) bv = (bv + 1 + rng.rand_int(q - 1)) % q;
            } else {
                if (d1.size() > 48) {
                    for (int i = 0; i < 48; ++i)
                        std::swap(d1[i], d1[i + rng.rand_int((uint32_t)d1.size() - i)]);
                    d1.resize(48);
                }
                for (auto [r, dpos] : d1) {
                    int col = pu.c[dpos];
                    const uint8_t* row = &cur[(size_t)r * k];
                    uint8_t old_v = row[col], new_v = want[dpos];
                    int delta = 0;
                    for (auto [ui, pos] : col_u[col]) {
                        const auto& u = ulist[ui];
                        uint32_t code = 0;
                        for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
                        int stride = pow_q[t - 1 - pos];
                        uint32_t ncode = (uint32_t)((int)code + ((int)new_v - (int)old_v) * stride);
                        const uint16_t* cv = &ccov[(size_t)ui * qt];
                        if (cv[code] == 1) delta++;
                        if (cv[ncode] == 0) delta--;
                    }
                    if (n_miss + delta == 0) {
                        best_d = -1000000000; br = r; bc = col; bv = new_v; cnt = 1;
                        break;
                    }
                    if (delta < all_d) { all_d = delta; ar = r; ac = col; av = new_v; acnt = 1; }
                    else if (delta == all_d && rng.rand_int(++acnt) == 0) { ar = r; ac = col; av = new_v; }
                    bool ok_tabu = (!use_tabu) || (tabu[((size_t)r * k + col) * q + new_v] <= ep0 + iter) || (n_miss + delta < lbest);
                    if (ok_tabu) {
                        if (delta < best_d) { best_d = delta; br = r; bc = col; bv = new_v; cnt = 1; }
                        else if (delta == best_d && rng.rand_int(++cnt) == 0) { br = r; bc = col; bv = new_v; }
                    }
                }
                if (cnt == 0) { br = ar; bc = ac; bv = av; }
            }

            if (br >= 0 && cur[(size_t)br * k + bc] != bv) {
                uint8_t* row = &cur[(size_t)br * k];
                uint8_t old_v = row[bc];
                if (use_tabu) {
                    int ten = 5 + std::min(20, n_miss / 2) + (int)rng.rand_int(8);
                    tabu[((size_t)br * k + bc) * q + old_v] = ep0 + iter + (uint32_t)ten;
                }
                for (auto [ui, pos] : col_u[bc]) {
                    const auto& u = ulist[ui];
                    uint32_t code = 0;
                    for (int j = 0; j < t; ++j) code = code * q + row[u.c[j]];
                    int stride = pow_q[t - 1 - pos];
                    uint32_t ncode = (uint32_t)((int)code + ((int)bv - (int)old_v) * stride);
                    size_t s_old = (size_t)ui * qt + code;
                    size_t s_new = (size_t)ui * qt + ncode;
                    if (ccov[s_old] < 65000) {
                        if (ccov[s_old] == 1) add_m(s_old);
                        ccov[s_old]--;
                    }
                    if (ccov[s_new] < 65000) {
                        if (ccov[s_new] == 0) rem_m(s_new);
                        ccov[s_new]++;
                    }
                }
                row[bc] = (uint8_t)bv;
                n_miss = (int)mlist.size();
                if (n_miss < lbest) { lbest = n_miss; no_imp = 0; }
                else no_imp++;
            } else break;
            iter++;
        }
        epoch = ep0 + iter + 64;

        for (size_t s : mlist) mpos[s] = -1;

        if (n_miss == 0) {
            std::swap(flat, cur);
            std::swap(cov, ccov);
            M = Mc;
            consec_fail = 0;
        } else {
            consec_fail++;
        }
    }
    patch.resize(M);
    for (int r = 0; r < M; ++r) {
        patch[r].assign(flat.begin() + (size_t)r * k, flat.begin() + (size_t)(r + 1) * k);
    }
}

std::vector<std::vector<uint8_t>> patch_uncov_v2(
    int t, int q, int k,
    const std::vector<std::vector<uint8_t>>& base_rows,
    const std::vector<TSet>& ulist_in, int n_restarts, double comp_sec,
    int max_patch_allowed,
    int threads, uint64_t seed, int* active_u_out = nullptr, int* greedy_sz_out = nullptr)
{
    int Uin = (int)ulist_in.size();
    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    int pow_q[7]; pow_q[0] = 1; for (int i = 1; i <= t; ++i) pow_q[i] = pow_q[i - 1] * q;
    std::vector<std::vector<uint32_t>> raw_miss(Uin);
    int N_base = (int)base_rows.size();
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int ui = 0; ui < Uin; ++ui) {
        std::vector<uint8_t> seen(qt, 0);
        const auto& u = ulist_in[ui];
        for (int r = 0; r < N_base; ++r) {
            const auto& br = base_rows[r];
            uint32_t code = 0;
            for (int j = 0; j < t; ++j) code = code * q + br[u.c[j]];
            seen[code] = 1;
        }
        for (uint32_t code = 0; code < (uint32_t)qt; ++code) if (!seen[code]) raw_miss[ui].push_back(code);
    }
    std::vector<TSet> ulist;
    std::vector<std::vector<uint32_t>> miss_tups;
    for (int ui = 0; ui < Uin; ++ui) {
        if (!raw_miss[ui].empty()) {
            ulist.push_back(ulist_in[ui]);
            miss_tups.push_back(std::move(raw_miss[ui]));
        }
    }
    int U = (int)ulist.size();
    if (active_u_out) *active_u_out = U;
    if (greedy_sz_out) *greedy_sz_out = 0;
    if (U == 0) return {};

    int max_miss_one = 0;
    long long tot_miss_all = 0;
    for (int ui = 0; ui < U; ++ui) {
        int sz = (int)miss_tups[ui].size();
        if (sz > max_miss_one) max_miss_one = sz;
        tot_miss_all += sz;
    }
    if (max_miss_one > max_patch_allowed) {
        if (greedy_sz_out) *greedy_sz_out = max_miss_one;
        return {};
    }
    if (tot_miss_all > 600000) n_restarts = std::min(n_restarts, 4);

    std::vector<uint8_t> is_act(k, 0);
    std::vector<std::vector<int>> col_to_u(k);
    for (int ui = 0; ui < U; ++ui)
        for (int j = 0; j < t; ++j) { is_act[ulist[ui].c[j]] = 1; col_to_u[ulist[ui].c[j]].push_back(ui); }
    std::vector<int> act_cols;
    for (int c = 0; c < k; ++c) if (is_act[c]) act_cols.push_back(c);

    // Memory-safe thread cap for greedy restarts
    int g_thr = threads;
    size_t mem_per_thr = (size_t)U * (size_t)qt + 4ULL * 1024 * 1024;
    while (g_thr > 1 && (size_t)g_thr * mem_per_thr > 6ULL * 1024 * 1024 * 1024) g_thr /= 2;

    std::vector<std::vector<uint8_t>> best_patch;
    std::atomic<int> best_sz(std::min(1000000000, max_patch_allowed + 1));
    #pragma omp parallel for schedule(dynamic, 1) num_threads(g_thr)
    for (int rst = 0; rst < n_restarts; ++rst) {
        RNG rng(seed + (uint64_t)rst * 999983ULL + 17ULL);
        std::vector<std::vector<uint8_t>> need(U, std::vector<uint8_t>(qt, 0));
        std::vector<std::vector<uint32_t>> rem_list = miss_tups;
        std::vector<int> rem_cnt(U, 0);
        int tot_rem = 0;
        for (int ui = 0; ui < U; ++ui) {
            for (uint32_t code : miss_tups[ui]) need[ui][code] = 1;
            rem_cnt[ui] = (int)miss_tups[ui].size();
            tot_rem += rem_cnt[ui];
        }
        std::vector<std::vector<uint8_t>> patch;
        int nc_base = (tot_rem > 200000) ? 4 : ((tot_rem > 50000) ? 8 : 12);
        while (tot_rem > 0) {
            if ((int)patch.size() >= best_sz.load(std::memory_order_relaxed)) break;
            int max_rc = 0, pick_u = -1, cnt = 0;
            for (int ui = 0; ui < U; ++ui) {
                if (rem_cnt[ui] > max_rc) { max_rc = rem_cnt[ui]; pick_u = ui; cnt = 1; }
                else if (rem_cnt[ui] == max_rc && max_rc > 0 && rng.rand_int(++cnt) == 0) pick_u = ui;
            }
            if (pick_u < 0) break;
            { size_t w = 0; for (uint32_t code : rem_list[pick_u]) if (need[pick_u][code]) rem_list[pick_u][w++] = code; rem_list[pick_u].resize(w); }
            int ncands = std::min((int)rem_list[pick_u].size(), nc_base);
            std::vector<uint8_t> best_row(k, 0);
            double best_score = -1.0;
            for (int ci = 0; ci < ncands; ++ci) {
                uint32_t seed_code = rem_list[pick_u][rng.rand_int((uint32_t)rem_list[pick_u].size())];
                std::vector<int8_t> row(k, -1);
                uint32_t tmp = seed_code;
                for (int j = t - 1; j >= 0; --j) { row[ulist[pick_u].c[j]] = (int8_t)(tmp % q); tmp /= q; }
                std::vector<std::pair<int, int>> rem_cols;
                for (int c : act_cols) {
                    if (row[c] >= 0) continue;
                    int sc = 0; for (int ui : col_to_u[c]) sc += rem_cnt[ui];
                    if (sc > 0) rem_cols.push_back({-sc, c});
                }
                std::sort(rem_cols.begin(), rem_cols.end());
                for (auto [nsc, col] : rem_cols) {
                    double sym_sc[32] = {0};
                    for (int ui : col_to_u[col]) {
                        if (rem_cnt[ui] == 0) continue;
                        const auto& u = ulist[ui];
                        int n_un = 0, cpos = -1, upos = -1;
                        for (int j = 0; j < t; ++j) {
                            if (u.c[j] == col) cpos = j;
                            else if (row[u.c[j]] < 0) { n_un++; upos = j; }
                        }
                        if (n_un == 0) {
                            double w = 1.0 + 0.05 * rem_cnt[ui] + (rem_cnt[ui] >= max_rc - 1 ? 12.0 : 0.0);
                            uint32_t bc = 0;
                            for (int j = 0; j < t; ++j) bc = bc * q + (j == cpos ? 0 : row[u.c[j]]);
                            uint32_t mc = pow_q[t - 1 - cpos];
                            for (int v = 0; v < q; ++v) if (need[ui][bc + v * mc]) sym_sc[v] += w;
                        } else if (n_un == 1) {
                            uint32_t bc = 0;
                            for (int j = 0; j < t; ++j) bc = bc * q + ((j == cpos || j == upos) ? 0 : row[u.c[j]]);
                            uint32_t mc = pow_q[t - 1 - cpos], mu = pow_q[t - 1 - upos];
                            double w = 0.05 * (1.0 + (rem_cnt[ui] >= max_rc - 1 ? 6.0 : 0.0));
                            for (int v = 0; v < q; ++v) {
                                uint32_t bcv = bc + v * mc;
                                for (int v2 = 0; v2 < q; ++v2) if (need[ui][bcv + v2 * mu]) { sym_sc[v] += w; break; }
                            }
                        }
                    }
                    double bs = -1e18; int bv = 0, bcnt = 0;
                    for (int v = 0; v < q; ++v) {
                        if (sym_sc[v] > bs + 1e-12) { bs = sym_sc[v]; bv = v; bcnt = 1; }
                        else if (std::abs(sym_sc[v] - bs) <= 1e-12 && rng.rand_int(++bcnt) == 0) bv = v;
                    }
                    row[col] = (int8_t)bv;
                }
                double tot_sc = 0.0;
                for (int ui = 0; ui < U; ++ui) {
                    if (rem_cnt[ui] == 0) continue;
                    const auto& u = ulist[ui];
                    uint32_t code = 0;
                    for (int j = 0; j < t; ++j) code = code * q + (row[u.c[j]] >= 0 ? row[u.c[j]] : 0);
                    if (need[ui][code]) tot_sc += 1.0 + (rem_cnt[ui] >= max_rc - 1 ? 12.0 : 0.05 * rem_cnt[ui]);
                }
                if (tot_sc > best_score) {
                    best_score = tot_sc;
                    for (int c = 0; c < k; ++c) best_row[c] = (uint8_t)(row[c] >= 0 ? row[c] : 0);
                }
            }
            for (int ui = 0; ui < U; ++ui) {
                if (rem_cnt[ui] == 0) continue;
                const auto& u = ulist[ui];
                uint32_t code = 0;
                for (int j = 0; j < t; ++j) code = code * q + best_row[u.c[j]];
                if (need[ui][code]) { need[ui][code] = 0; rem_cnt[ui]--; tot_rem--; }
            }
            patch.push_back(std::move(best_row));
        }
        if (tot_rem == 0) {
            #pragma omp critical
            {
                if ((int)patch.size() < best_sz.load()) {
                    best_sz.store((int)patch.size());
                    best_patch = std::move(patch);
                }
            }
        }
    }

    if (greedy_sz_out) *greedy_sz_out = (int)best_patch.size();
    if (!best_patch.empty() && comp_sec > 0.0) {
        // Run multi-restart parallel Patch-Tabu Compression (up to 4 threads if memory allows)
        int c_thr = std::min(4, threads);
        size_t tot_slots = (size_t)U * (size_t)qt;
        while (c_thr > 1 && (size_t)c_thr * tot_slots * 2ULL > 512ULL * 1024 * 1024) c_thr /= 2;
        if (tot_slots * 2ULL <= 256ULL * 1024 * 1024) {
            std::vector<std::vector<std::vector<uint8_t>>> cand_patches(c_thr, best_patch);
            #pragma omp parallel for num_threads(c_thr)
            for (int ci = 0; ci < c_thr; ++ci) {
                compress_patch_tabu(t, q, k, ulist, miss_tups, cand_patches[ci], comp_sec, seed + 1234567ULL * (ci + 1));
            }
            for (int ci = 0; ci < c_thr; ++ci) {
                if (cand_patches[ci].size() < best_patch.size()) best_patch = std::move(cand_patches[ci]);
            }
        }
    }
    return best_patch;
}

void write_ca_file(const std::string& path, const std::vector<std::vector<uint8_t>>& base_rows,
                   const std::vector<std::vector<uint8_t>>& patch, int k) {
    std::ofstream f(path);
    for (const auto& r : base_rows) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << (int)r[c]; }
        f << '\n';
    }
    for (const auto& r : patch) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << (int)r[c]; }
        f << '\n';
    }
}

void save_cphf_file(const std::string& path, bool is_proj, int t, int q, int nrows, int k,
                    const std::vector<std::vector<int>>& M) {
    std::ofstream f(path);
    f << "CPHF_V2 " << (is_proj ? 1 : 0) << ' ' << t << ' ' << q << ' ' << nrows << ' ' << k << '\n';
    for (int r = 0; r < nrows; ++r) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << M[r][c]; }
        f << '\n';
    }
}

bool load_cphf_file(const std::string& path, bool& is_proj, int& t, int& q, int& nrows, int& k,
                    std::vector<std::vector<int>>& M) {
    std::ifstream f(path);
    if (!f) return false;
    std::string magic; int pj;
    if (!(f >> magic >> pj >> t >> q >> nrows >> k) || magic != "CPHF_V2") return false;
    is_proj = (pj != 0);
    M.assign(nrows, std::vector<int>(k));
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < k; ++c)
            if (!(f >> M[r][c])) return false;
    return true;
}

struct BoundTable {
    std::unordered_map<uint64_t, int> mp;
    static uint64_t key(int t, int k, int v) { return ((uint64_t)t << 40) | ((uint64_t)v << 20) | (uint64_t)k; }
    void load(const std::string& path) {
        if (path.empty()) return;
        std::ifstream f(path);
        int t, k, v, b;
        while (f >> t >> k >> v >> b) mp[key(t, k, v)] = b;
    }
    int get(int t, int k, int v, int fallback) const {
        auto it = mp.find(key(t, k, v));
        return (it != mp.end()) ? it->second : fallback;
    }
};

int main(int argc, char** argv) {
    if (argc < 14) {
        fprintf(stderr,
            "Usage: %s <aff|proj> <t> <q> <d> <B> <nrows> <t1_sec> <min_k_save> <max_ext> <max_patch_miss> <max_N_save> <threads> <out_dir> [options]\n"
            "Options:\n"
            "  --seed S          RNG seed (default 20261213)\n"
            "  --vlist v1,v2,... Target alphabets <= q (default q)\n"
            "  --comp SEC        Patch-tabu compression sec per step (default 1.5)\n"
            "  --bounds FILE     Per-(t,k,v) effective bound table (t k v eff_N)\n"
            "  --margin M        Allow N up to eff_N + M before stopping ext (default 0)\n"
            "  --save-cphf FILE  Save pure Stage-2/3 CPHF matrix\n"
            "  --load-cphf FILE  Skip Stage 1+2 and start Stage 3 from saved CPHF matrix\n"
            "  --tag TAG         Filename tag (default fps2)\n", argv[0]);
        return 1;
    }
    bool is_proj = (std::string(argv[1]) == "proj");
    int t = atoi(argv[2]), q = atoi(argv[3]), d = atoi(argv[4]), B = atoi(argv[5]), nrows = atoi(argv[6]);
    double t1_sec = atof(argv[7]);
    int min_k_save = atoi(argv[8]), max_ext = atoi(argv[9]), max_patch_miss = atoi(argv[10]);
    int max_N_save = atoi(argv[11]), threads = atoi(argv[12]);
    std::string out_dir = argv[13];

    uint64_t base_seed = 20261213ULL;
    std::vector<int> vlist;
    double comp_sec = 1.5;
    std::string bounds_path, save_cphf_path, load_cphf_path, tag = "fps2";
    int stop_margin = 0;

    for (int i = 14; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--seed" && i + 1 < argc) base_seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--vlist" && i + 1 < argc) {
            std::stringstream ss(argv[++i]); std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) vlist.push_back(atoi(tok.c_str()));
        }
        else if (a == "--comp" && i + 1 < argc) comp_sec = atof(argv[++i]);
        else if (a == "--bounds" && i + 1 < argc) bounds_path = argv[++i];
        else if (a == "--margin" && i + 1 < argc) stop_margin = atoi(argv[++i]);
        else if (a == "--save-cphf" && i + 1 < argc) save_cphf_path = argv[++i];
        else if (a == "--load-cphf" && i + 1 < argc) load_cphf_path = argv[++i];
        else if (a == "--tag" && i + 1 < argc) tag = argv[++i];
    }
    if (vlist.empty()) vlist.push_back(q);
    assert(t >= 4 && t <= 6 && nrows <= 16);

    BoundTable btab;
    btab.load(bounds_path);

    Space sp; sp.init(is_proj, t, q);
    int L = sp.L, P = sp.P;

    std::vector<std::vector<int>> cur_M;
    int cur_k = 0;
    auto t0 = std::chrono::steady_clock::now();

    if (!load_cphf_path.empty()) {
        bool lp = false; int lt = 0, lq = 0, lnr = 0, lk = 0;
        if (!load_cphf_file(load_cphf_path, lp, lt, lq, lnr, lk, cur_M)) {
            fprintf(stderr, "Failed to load CPHF from %s\n", load_cphf_path.c_str());
            return 1;
        }
        assert(lp == is_proj && lt == t && lq == q && lnr == nrows);
        cur_k = lk;
        printf("FPS2_LOADED %s: %s t=%d q=%d n=%d k=%d\n", load_cphf_path.c_str(), is_proj ? "PG" : "AG", t, q, nrows, cur_k);
        fflush(stdout);
    } else {
        if (L % d != 0) { fprintf(stderr, "d=%d does not divide L=%d\n", d, L); return 1; }
        int step = L / d, k0 = B * d;

        std::vector<int> good_muls;
        for (int m = 1; m < d; ++m) if (std::gcd(m, d) == 1) good_muls.push_back(m);

        std::vector<std::array<int, 6>> within_t;
        {
            int cur[6]; cur[0] = 0;
            auto rec = [&](auto&& self, int st, int dep) -> void {
                if (dep == t) {
                    std::array<int, 6> base{}; for (int i = 0; i < t; ++i) base[i] = cur[i];
                    bool canon = true;
                    for (int si = 1; si < t; ++si) {
                        int sh = cur[si]; std::array<int, 6> rot{};
                        for (int i = 0; i < t; ++i) rot[i] = (cur[i] - sh + d) % d;
                        std::sort(rot.begin(), rot.begin() + t);
                        if (rot < base) { canon = false; break; }
                    }
                    if (canon) within_t.push_back(base);
                    return;
                }
                for (int j = st; j <= d - (t - dep); ++j) { cur[dep] = j; self(self, j + 1, dep + 1); }
            };
            rec(rec, 1, 1);
        }

        auto check_within = [&](const std::vector<int>& muls, int lim = 1000000000) -> int {
            int miss = 0, ids[6];
            for (const auto& wt : within_t) {
                bool ok = false;
                for (int r = 0; r < nrows; ++r) {
                    ids[0] = 0;
                    for (int i = 1; i < t; ++i) ids[i] = (int)(((long long)wt[i] * muls[r] % d) * step);
                    if (sp.covers(ids)) { ok = true; break; }
                }
                if (!ok) { miss++; if (miss >= lim) return miss; }
            }
            return miss;
        };

        std::vector<CycT> xtuples;
        if (B >= 2) {
            int cur[6];
            auto rec = [&](auto&& self, int b1, int st, int dep) -> void {
                if (dep == t) {
                    if (cur[t - 1] / d == b1) return;
                    bool canon = true; std::array<int, 6> base{};
                    for (int i = 0; i < t; ++i) base[i] = cur[i];
                    for (int si = 1; si < t; ++si) {
                        if (cur[si] / d != b1) break;
                        int sh = cur[si] % d; std::array<int, 6> rot{};
                        for (int i = 0; i < t; ++i) rot[i] = (cur[i] / d) * d + ((cur[i] % d) - sh + d) % d;
                        std::sort(rot.begin(), rot.begin() + t);
                        if (rot < base) { canon = false; break; }
                    }
                    if (canon) {
                        CycT ct{}; for (int i = 0; i < t; ++i) { ct.b[i] = (uint8_t)(cur[i] / d); ct.j[i] = (uint8_t)(cur[i] % d); }
                        xtuples.push_back(ct);
                    }
                    return;
                }
                for (int c = st; c <= k0 - (t - dep); ++c) { cur[dep] = c; self(self, b1, c + 1, dep + 1); }
            };
            for (int b1 = 0; b1 < B; ++b1) { cur[0] = b1 * d; rec(rec, b1, b1 * d + 1, 1); }
        }
        std::vector<std::vector<int>> orb_x(B);
        for (int qi = 0; qi < (int)xtuples.size(); ++qi) {
            for (int i = 0; i < t; ++i) {
                bool dup = false; for (int p = 0; p < i; ++p) if (xtuples[qi].b[p] == xtuples[qi].b[i]) dup = true;
                if (!dup) orb_x[xtuples[qi].b[i]].push_back(qi);
            }
        }

        std::atomic<bool> found(false);
        int global_best = 1000000000;
        std::vector<int> best_muls;
        std::vector<std::vector<int>> best_offs;

        #pragma omp parallel num_threads(threads)
        {
            int tid = omp_get_thread_num();
            RNG rng(base_seed + (uint64_t)tid * 1000003ULL + 71ULL);
            std::vector<int> muls(nrows, 1);
            std::vector<std::vector<int>> offs(nrows, std::vector<int>(B, 0));
            int nX = (int)xtuples.size();
            std::vector<uint8_t> rcov((size_t)nrows * nX, 0), tcov(nX, 0);
            std::vector<int> mpos(nX, -1), mlist; mlist.reserve(std::max(1024, nX / 4));
            auto add_m = [&](int qi) { mpos[qi] = (int)mlist.size(); mlist.push_back(qi); };
            auto rem_m = [&](int qi) {
                int p = mpos[qi]; int last = mlist.back();
                mlist[p] = last; mpos[last] = p; mlist.pop_back(); mpos[qi] = -1;
            };
            std::vector<int> active_sh, active_wt, active_multi, active_mwt;
            std::vector<HP> active_hp;
            active_sh.reserve(4096); active_wt.reserve(4096); active_hp.reserve(4096);
            active_multi.reserve(1024); active_mwt.reserve(1024);

            auto pick_muls = [&]() -> int {
                int bm = 1000000000; std::vector<int> best_m(nrows, 1);
                int ntries = (B == 1) ? 40000 : 2000;
                for (int tr = 0; tr < ntries; ++tr) {
                    if ((tr & 63) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                    muls[0] = 1;
                    for (int r = 1; r < nrows; ++r) muls[r] = good_muls[rng.rand_int((uint32_t)good_muls.size())];
                    int wm = check_within(muls, bm);
                    if (wm < bm) { bm = wm; best_m = muls; if (bm == 0) break; }
                }
                muls = best_m; return bm;
            };

            int ids[6];
            int cstep = (L <= 600) ? 1 : ((L + 599) / 600);
            bool use_paws = (tid % 4 != 3);
            int ten_base = 4 + (tid % 5) * 3;
            int ten_span = 6 + (tid % 4) * 4;
            double p_rw = 0.004 + 0.005 * (tid % 5);

            while (!found.load(std::memory_order_relaxed)) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                int wm = pick_muls();
                if (B == 1) {
                    if (wm < global_best) {
                        #pragma omp critical
                        { if (wm < global_best) { global_best = wm; best_muls = muls; best_offs = offs; } }
                    }
                    if (wm == 0) { found.store(true); break; }
                    continue;
                }
                for (int r = 0; r < nrows; ++r) { offs[r][0] = 0; for (int b = 1; b < B; ++b) offs[r][b] = (int)rng.rand_int(L); }
                std::fill(tcov.begin(), tcov.end(), 0);
                std::fill(mpos.begin(), mpos.end(), -1);
                mlist.clear();
                for (int r = 0; r < nrows; ++r) {
                    uint8_t* rc = &rcov[(size_t)r * nX]; int m = muls[r]; const auto& orow = offs[r];
                    for (int qi = 0; qi < nX; ++qi) {
                        const auto& xr = xtuples[qi];
                        for (int i = 0; i < t; ++i) ids[i] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                        uint8_t c = sp.covers(ids) ? 1 : 0;
                        rc[qi] = c; tcov[qi] += c;
                    }
                }
                for (int qi = 0; qi < nX; ++qi) if (tcov[qi] == 0) add_m(qi);
                int cur_xmiss = (int)mlist.size();
                int cur_miss = wm * B + cur_xmiss;
                int local_best = cur_miss;
                if (cur_miss < global_best) {
                    #pragma omp critical
                    { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                }
                if (cur_miss == 0) { found.store(true); break; }

                for (int sweep = 0; sweep < 15 && cur_xmiss > 0 && !found.load(std::memory_order_relaxed); ++sweep) {
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                    bool imp = false;
                    int nvars = nrows * (B - 1);
                    std::vector<int> order(nvars); std::iota(order.begin(), order.end(), 0);
                    for (int i = nvars - 1; i > 0; --i) std::swap(order[i], order[rng.rand_int(i + 1)]);
                    for (int vid : order) {
                        int r = vid / (B - 1), b = 1 + (vid % (B - 1));
                        uint8_t* rc = &rcov[(size_t)r * nX]; int m = muls[r]; const auto& orow = offs[r]; int old_v = orow[b];
                        active_hp.clear(); active_sh.clear(); active_multi.clear();
                        int cur_ua = 0;
                        for (int qi : orb_x[b]) {
                            if (tcov[qi] != rc[qi]) continue;
                            if (rc[qi] == 0) cur_ua++;
                            const auto& xr = xtuples[qi];
                            int cb = 0, bi = -1;
                            for (int i = 0; i < t; ++i) if (xr.b[i] == b) { cb++; bi = i; }
                            if (cb == 1) {
                                int oi = 0;
                                for (int i = 0; i < t; ++i) if (i != bi)
                                    ids[oi++] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                active_hp.push_back(sp.hyperplane(ids));
                                active_sh.push_back((int)((long long)xr.j[bi] * m % d) * step);
                            } else active_multi.push_back(qi);
                        }
                        if (active_hp.empty() && active_multi.empty()) continue;
                        int best_u = 1000000000, best_v = old_v, best_cnt = 0;
                        int st = (cur_xmiss <= 20) ? 1 : cstep;
                        int coff = (st > 1) ? (int)rng.rand_int(st) : 0;
                        int nA = (int)active_hp.size();
                        for (int cand = coff; cand < L; cand += st) {
                            int u = 0;
                            for (int ai = 0; ai < nA; ++ai) {
                                int pt = cand + active_sh[ai]; if (pt >= L) pt -= L;
                                if (!sp.covers_hp(active_hp[ai], pt)) { u++; if (u > best_u) break; }
                            }
                            if (u <= best_u) {
                                for (int qi : active_multi) {
                                    const auto& xr = xtuples[qi];
                                    for (int i = 0; i < t; ++i) {
                                        int base = (xr.b[i] == b) ? cand : orow[xr.b[i]];
                                        ids[i] = (base + (int)((long long)xr.j[i] * m % d) * step) % L;
                                    }
                                    if (!sp.covers(ids)) { u++; if (u > best_u) break; }
                                }
                            }
                            if (u < best_u) { best_u = u; best_v = cand; best_cnt = 1; }
                            else if (u == best_u && rng.rand_int(++best_cnt) == 0) best_v = cand;
                        }
                        if (best_v != old_v && best_u <= cur_ua) {
                            offs[r][b] = best_v;
                            for (int qi : orb_x[b]) {
                                const auto& xr = xtuples[qi];
                                for (int i = 0; i < t; ++i) ids[i] = (offs[r][xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                uint8_t nc = sp.covers(ids) ? 1 : 0;
                                if (nc != rc[qi]) {
                                    uint8_t ot = tcov[qi], nt = (uint8_t)(ot - rc[qi] + nc);
                                    rc[qi] = nc; tcov[qi] = nt;
                                    if (ot == 0 && nt > 0) rem_m(qi);
                                    else if (ot > 0 && nt == 0) add_m(qi);
                                }
                            }
                            cur_xmiss = (int)mlist.size(); cur_miss = wm * B + cur_xmiss;
                            if (best_u < cur_ua) imp = true;
                            if (cur_miss < local_best) {
                                local_best = cur_miss;
                                if (cur_miss < global_best) {
                                    #pragma omp critical
                                    { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                                }
                            }
                            if (cur_miss == 0) { found.store(true); break; }
                        }
                    }
                    if (!imp) break;
                }

                std::vector<uint32_t> vtabu((size_t)nrows * B * L, 0);
                std::vector<uint16_t> wt(nX, 1);
                std::vector<int> bumped; bumped.reserve(4096);
                int bump_cnt = 0, no_imp = 0;
                int max_no_imp = (cur_xmiss <= 15) ? 400 : 120;
                uint32_t step_cnt = 0;

                while (cur_xmiss > 0 && no_imp < max_no_imp && !found.load(std::memory_order_relaxed)) {
                    if ((step_cnt & 15) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                    int pick_qi = mlist[rng.rand_int((uint32_t)cur_xmiss)];
                    const auto& pqr = xtuples[pick_qi];
                    int best_delta = 1000000000, best_r = -1, best_b = -1, best_v = -1, best_cnt = 0;
                    int all_delta = 1000000000, all_r = -1, all_b = -1, all_v = -1, all_cnt = 0;

                    if (rng.rand_double() < p_rw) {
                        best_r = (int)rng.rand_int(nrows);
                        int b = pqr.b[rng.rand_int(t)];
                        if (b == 0) b = 1 + (int)rng.rand_int(B - 1);
                        best_b = b; best_v = (int)rng.rand_int(L);
                    } else {
                        for (int bi = 0; bi < t; ++bi) {
                            int b = pqr.b[bi];
                            if (b == 0) continue;
                            bool dup = false; for (int p = 0; p < bi; ++p) if (pqr.b[p] == b) dup = true;
                            if (dup) continue;
                            for (int r = 0; r < nrows; ++r) {
                                uint8_t* rc = &rcov[(size_t)r * nX]; int m = muls[r]; const auto& orow = offs[r]; int old_v = orow[b];
                                active_hp.clear(); active_sh.clear(); active_wt.clear(); active_multi.clear(); active_mwt.clear();
                                int cur_sc = 0, cur_raw = 0;
                                for (int qi : orb_x[b]) {
                                    if (tcov[qi] != rc[qi]) continue;
                                    int w = use_paws ? wt[qi] : 1;
                                    if (rc[qi] == 0) { cur_sc += w; cur_raw++; }
                                    const auto& xr = xtuples[qi];
                                    int cb = 0, bi2 = -1;
                                    for (int i = 0; i < t; ++i) if (xr.b[i] == b) { cb++; bi2 = i; }
                                    if (cb == 1) {
                                        int oi = 0;
                                        for (int i = 0; i < t; ++i) if (i != bi2)
                                            ids[oi++] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                        active_hp.push_back(sp.hyperplane(ids));
                                        active_sh.push_back((int)((long long)xr.j[bi2] * m % d) * step);
                                        active_wt.push_back(w);
                                    } else { active_multi.push_back(qi); active_mwt.push_back(w); }
                                }
                                int nA = (int)active_hp.size(), nM = (int)active_multi.size();
                                int st = (cur_xmiss <= 25) ? 1 : cstep;
                                int coff = (st > 1) ? (int)rng.rand_int(st) : 0;
                                for (int cand = coff; cand < L; cand += st) {
                                    if (cand == old_v) continue;
                                    int new_sc = 0, new_raw = 0;
                                    int cut = std::max(best_delta, all_delta);
                                    for (int ai = 0; ai < nA; ++ai) {
                                        int pt = cand + active_sh[ai]; if (pt >= L) pt -= L;
                                        if (!sp.covers_hp(active_hp[ai], pt)) {
                                            new_sc += active_wt[ai]; new_raw++;
                                            if (new_sc - cur_sc > cut) break;
                                        }
                                    }
                                    if (new_sc - cur_sc <= cut) {
                                        for (int mi = 0; mi < nM; ++mi) {
                                            const auto& xr = xtuples[active_multi[mi]];
                                            for (int i = 0; i < t; ++i) {
                                                int base = (xr.b[i] == b) ? cand : orow[xr.b[i]];
                                                ids[i] = (base + (int)((long long)xr.j[i] * m % d) * step) % L;
                                            }
                                            if (!sp.covers(ids)) {
                                                new_sc += active_mwt[mi]; new_raw++;
                                                if (new_sc - cur_sc > cut) break;
                                            }
                                        }
                                    }
                                    int delta = new_sc - cur_sc;
                                    int rdelta = new_raw - cur_raw;
                                    if (wm == 0 && cur_xmiss + rdelta == 0) {
                                        best_delta = -1000000000; best_r = r; best_b = b; best_v = cand; best_cnt = 1;
                                        break;
                                    }
                                    if (delta < all_delta) { all_delta = delta; all_r = r; all_b = b; all_v = cand; all_cnt = 1; }
                                    else if (delta == all_delta && rng.rand_int(++all_cnt) == 0) { all_r = r; all_b = b; all_v = cand; }
                                    if (vtabu[((size_t)r * B + b) * L + cand] <= step_cnt || cur_miss + rdelta < local_best) {
                                        if (delta < best_delta) { best_delta = delta; best_r = r; best_b = b; best_v = cand; best_cnt = 1; }
                                        else if (delta == best_delta && rng.rand_int(++best_cnt) == 0) { best_r = r; best_b = b; best_v = cand; }
                                    }
                                }
                                if (best_delta == -1000000000) break;
                            }
                            if (best_delta == -1000000000) break;
                        }
                        if (best_cnt == 0) { best_r = all_r; best_b = all_b; best_v = all_v; best_delta = all_delta; }
                        if (use_paws && best_delta >= 0) {
                            for (int mqi : mlist) {
                                if (wt[mqi] == 1) bumped.push_back(mqi);
                                if (wt[mqi] < 60000) wt[mqi]++;
                            }
                            if (++bump_cnt >= 6 + (tid % 5) * 4) {
                                bump_cnt = 0; size_t wj = 0;
                                for (size_t i = 0; i < bumped.size(); ++i) {
                                    int bqi = bumped[i];
                                    if (--wt[bqi] > 1) bumped[wj++] = bqi;
                                }
                                bumped.resize(wj);
                            }
                        }
                    }
                    if (best_r >= 0 && offs[best_r][best_b] != best_v) {
                        int old_v = offs[best_r][best_b];
                        int ten = ten_base + std::min(25, cur_xmiss / 2) + (int)rng.rand_int(ten_span);
                        vtabu[((size_t)best_r * B + best_b) * L + old_v] = step_cnt + (uint32_t)ten;
                        offs[best_r][best_b] = best_v;
                        uint8_t* rc = &rcov[(size_t)best_r * nX]; int m = muls[best_r];
                        for (int qi : orb_x[best_b]) {
                            const auto& xr = xtuples[qi];
                            for (int i = 0; i < t; ++i) ids[i] = (offs[best_r][xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                            uint8_t nc = sp.covers(ids) ? 1 : 0;
                            if (nc != rc[qi]) {
                                uint8_t ot = tcov[qi], nt = (uint8_t)(ot - rc[qi] + nc);
                                rc[qi] = nc; tcov[qi] = nt;
                                if (ot == 0 && nt > 0) rem_m(qi);
                                else if (ot > 0 && nt == 0) add_m(qi);
                            }
                        }
                        cur_xmiss = (int)mlist.size(); cur_miss = wm * B + cur_xmiss;
                        if (cur_miss < local_best) {
                            local_best = cur_miss; no_imp = 0;
                            if (cur_miss < global_best) {
                                #pragma omp critical
                                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                            }
                            if (cur_miss == 0) { found.store(true); break; }
                        } else no_imp++;
                    } else break;
                    step_cnt++;
                }
            }
        }

        if (best_muls.empty()) { printf("FPS2_FAIL\n"); return 1; }
        double dt1 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        std::vector<std::vector<int>> cphf(nrows, std::vector<int>(k0));
        for (int r = 0; r < nrows; ++r)
            for (int b = 0; b < B; ++b)
                for (int j = 0; j < d; ++j)
                    cphf[r][b * d + j] = (best_offs[r][b] + (int)((long long)j * best_muls[r] % d) * step) % L;

        std::vector<TSet> uncov;
        #pragma omp parallel num_threads(threads)
        {
            std::vector<TSet> loc;
            #pragma omp for schedule(dynamic, 1)
            for (int c0 = 0; c0 <= k0 - t; ++c0) {
                int cur[6]; cur[0] = c0;
                auto rec = [&](auto&& self, int st, int dep) -> void {
                    if (dep == t - 1) {
                        HP hps[16]; int ids[6];
                        for (int r = 0; r < nrows; ++r) {
                            for (int i = 0; i < t - 1; ++i) ids[i] = cphf[r][cur[i]];
                            hps[r] = sp.hyperplane(ids);
                        }
                        for (int cl = st; cl < k0; ++cl) {
                            bool ok = false;
                            for (int r = 0; r < nrows; ++r) if (sp.covers_hp(hps[r], cphf[r][cl])) { ok = true; break; }
                            if (!ok) {
                                TSet u{}; for (int i = 0; i < t - 1; ++i) u.c[i] = (uint16_t)cur[i]; u.c[t - 1] = (uint16_t)cl;
                                loc.push_back(u);
                            }
                        }
                        return;
                    }
                    for (int c = st; c <= k0 - (t - dep); ++c) { cur[dep] = c; self(self, c + 1, dep + 1); }
                };
                rec(rec, c0 + 1, 1);
            }
            #pragma omp critical
            { uncov.insert(uncov.end(), loc.begin(), loc.end()); }
        }

        // STAGE 2: Hitting-set deletion -> exact pure CPHF at k_del
        std::vector<uint8_t> best_keep(k0, 1);
        int k_del = k0;
        if (!uncov.empty()) {
            k_del = 0;
            RNG hrng(base_seed + 999);
            int nt = (uncov.size() < 4000) ? 200 : 40;
            for (int tr = 0; tr < nt; ++tr) {
                std::vector<uint8_t> alive(k0, 1), u_alive(uncov.size(), 1);
                int rem = (int)uncov.size(), kept = k0;
                while (rem > 0) {
                    std::vector<int> deg(k0, 0);
                    for (size_t i = 0; i < uncov.size(); ++i) if (u_alive[i])
                        for (int j = 0; j < t; ++j) deg[uncov[i].c[j]]++;
                    int md = 0, pk = -1, cnt = 0;
                    for (int c = 0; c < k0; ++c) if (alive[c] && deg[c] > 0) {
                        if (deg[c] > md) { md = deg[c]; pk = c; cnt = 1; }
                        else if (deg[c] == md && hrng.rand_int(++cnt) == 0) pk = c;
                    }
                    if (pk < 0) break;
                    alive[pk] = 0; kept--;
                    for (size_t i = 0; i < uncov.size(); ++i) if (u_alive[i])
                        for (int j = 0; j < t; ++j) if (uncov[i].c[j] == pk) { u_alive[i] = 0; rem--; break; }
                }
                if (kept > k_del) { k_del = kept; best_keep = alive; }
            }
        }

        cur_M.assign(nrows, {});
        for (int r = 0; r < nrows; ++r)
            for (int c = 0; c < k0; ++c) if (best_keep[c]) cur_M[r].push_back(cphf[r][c]);
        cur_k = k_del;

        printf("FPS2_%s t=%d q=%d d=%d B=%d n=%d k0=%d | s1=%d uncov=%zu -> k_del=%d [%.2fs]\n",
               is_proj ? "PG" : "AG", t, q, d, B, nrows, k0, global_best, uncov.size(), cur_k, dt1);
        fflush(stdout);

        if (!save_cphf_path.empty()) save_cphf_file(save_cphf_path, is_proj, t, q, nrows, cur_k, cur_M);

        // Save pure exact for all v in vlist!
        std::vector<std::vector<uint8_t>> raw_base;
        expand_space(sp, cur_M, nrows, cur_k, raw_base);
        for (int out_v : vlist) {
            std::vector<std::vector<uint8_t>> vr = (out_v < q) ? fuse_rows(raw_base, cur_k, out_v, true) : raw_base;
            int Nb = (int)vr.size();
            int lim = btab.get(t, cur_k, out_v, max_N_save + 1);
            if (cur_k >= min_k_save && Nb < lim && Nb <= max_N_save) {
                std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(cur_k) + "_v" + std::to_string(out_v)
                                 + "__N" + std::to_string(Nb) + "_" + tag + "_" + (is_proj ? "pg" : "ag") + ".txt";
                write_ca_file(fn, vr, {}, cur_k);
                printf("  >>> RECORD_PURE %s (N=%d < eff=%d, gain=-%d)\n", fn.c_str(), Nb, lim, lim - Nb);
                fflush(stdout);
            }
        }

        // Direct patch of k0 if uncov small
        if (!uncov.empty() && (int)uncov.size() <= max_patch_miss && k0 >= min_k_save) {
            std::vector<std::vector<uint8_t>> k0_raw;
            expand_space(sp, cphf, nrows, k0, k0_raw);
            for (int out_v : vlist) {
                std::vector<std::vector<uint8_t>> k0_v = (out_v < q) ? fuse_rows(k0_raw, k0, out_v, true) : k0_raw;
                int N0 = (int)k0_v.size();
                int lim = btab.get(t, k0, out_v, max_N_save + 1);
                if (N0 >= lim) continue;
                int act_u = 0, gsz = 0;
                int allow = std::min(max_N_save, lim + stop_margin) - N0 + 2000;
                auto patch = patch_uncov_v2(t, out_v, k0, k0_v, uncov, 16, comp_sec, allow, threads, base_seed + 555ULL + out_v, &act_u, &gsz);
                if (patch.empty() && act_u > 0) {
                    printf("  k0=%d v=%d DIRECT_PATCH ABORT (lb/greedy > allow=%d)\n", k0, out_v, allow);
                    fflush(stdout);
                    continue;
                }
                int N_tot = N0 + (int)patch.size();
                printf("  k0=%d v=%d DIRECT_PATCH (uncov=%zu act=%d greedy=%d -> comp=%zu -> N=%d vs eff=%d)\n",
                       k0, out_v, uncov.size(), act_u, gsz, patch.size(), N_tot, lim);
                fflush(stdout);
                if (N_tot < lim && N_tot <= max_N_save) {
                    std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(k0) + "_v" + std::to_string(out_v)
                                     + "__N" + std::to_string(N_tot) + "_" + tag + "_dp.txt";
                    write_ca_file(fn, k0_v, patch, k0);
                    printf("  >>> RECORD_DP %s (N=%d < eff=%d, gain=-%d)\n", fn.c_str(), N_tot, lim, lim - N_tot);
                    fflush(stdout);
                }
            }
        }
    }

    // STAGE 3: Coordinate-Descent Column Extension + Multi-Fuse Patch-Tabu Staircase!
    std::vector<TSet> cum_uncov;
    int consec_no_hit = 0;
    for (int ext = 1; ext <= max_ext; ++ext) {
        size_t n_tm1 = 1;
        for (int i = 0; i < t - 1; ++i) n_tm1 = n_tm1 * (cur_k - i) / (i + 1);
        if (n_tm1 > 1800000) break;

        std::vector<TSet> tm1; tm1.reserve(n_tm1);
        {
            uint16_t cur[6];
            auto rec = [&](auto&& self, int st, int dep) -> void {
                if (dep == t - 1) { TSet ts{}; for (int i = 0; i < t - 1; ++i) ts.c[i] = cur[i]; tm1.push_back(ts); return; }
                for (int c = st; c <= cur_k - (t - 1 - dep); ++c) { cur[dep] = (uint16_t)c; self(self, c + 1, dep + 1); }
            };
            rec(rec, 0, 0);
        }
        int nT1 = (int)tm1.size();
        std::vector<HP> hps((size_t)nT1 * nrows);
        #pragma omp parallel for schedule(static) num_threads(threads)
        for (int ti = 0; ti < nT1; ++ti) {
            int ids[6];
            for (int r = 0; r < nrows; ++r) {
                for (int j = 0; j < t - 1; ++j) ids[j] = cur_M[r][tm1[ti].c[j]];
                hps[(size_t)ti * nrows + r] = sp.hyperplane(ids);
            }
        }

        std::atomic<int> best_new_u(1000000000);
        std::vector<int> best_col(nrows, 0);
        int restarts_per_thr = (nT1 < 25000) ? 48 : ((nT1 < 120000) ? 16 : 6);

        #pragma omp parallel num_threads(threads)
        {
            int tid = omp_get_thread_num();
            RNG rng(base_seed + ext * 99991ULL + (uint64_t)tid * 1000003ULL);
            std::vector<uint8_t> rcov((size_t)nrows * nT1, 0), tcov(nT1, 0);
            std::vector<int> crit; crit.reserve(4096);
            int col[16];
            int cstep = (P <= 4100) ? 1 : ((P + 2999) / 3000);

            for (int rst = 0; rst < restarts_per_thr; ++rst) {
                if (best_new_u.load(std::memory_order_relaxed) == 0) break;
                for (int r = 0; r < nrows; ++r) col[r] = (int)rng.rand_int(P);
                std::fill(tcov.begin(), tcov.end(), 0);
                for (int r = 0; r < nrows; ++r) {
                    uint8_t* rc = &rcov[(size_t)r * nT1];
                    for (int ti = 0; ti < nT1; ++ti) {
                        uint8_t cv = sp.covers_hp(hps[(size_t)ti * nrows + r], col[r]) ? 1 : 0;
                        rc[ti] = cv; tcov[ti] += cv;
                    }
                }
                int u_cur = 0; for (int ti = 0; ti < nT1; ++ti) if (tcov[ti] == 0) u_cur++;
                for (int pass = 0; pass < 6 && u_cur > 0; ++pass) {
                    bool imp = false;
                    for (int r = 0; r < nrows && u_cur > 0; ++r) {
                        uint8_t* rc = &rcov[(size_t)r * nT1];
                        crit.clear();
                        int cur_ua = 0;
                        for (int ti = 0; ti < nT1; ++ti) {
                            if (tcov[ti] == rc[ti]) {
                                crit.push_back(ti);
                                if (rc[ti] == 0) cur_ua++;
                            }
                        }
                        if (crit.empty()) continue;
                        int best_u = cur_ua, best_v = col[r], best_cnt = 1;
                        int coff = (cstep > 1) ? (int)rng.rand_int(cstep) : 0;
                        for (int cand = coff; cand < P; cand += cstep) {
                            int u = 0;
                            for (int ti : crit) {
                                if (!sp.covers_hp(hps[(size_t)ti * nrows + r], cand)) { u++; if (u > best_u) break; }
                            }
                            if (u < best_u) { best_u = u; best_v = cand; best_cnt = 1; if (u == 0) break; }
                            else if (u == best_u && rng.rand_int(++best_cnt) == 0) best_v = cand;
                        }
                        if (best_v != col[r] && best_u <= cur_ua) {
                            col[r] = best_v;
                            for (int ti = 0; ti < nT1; ++ti) {
                                uint8_t nc = sp.covers_hp(hps[(size_t)ti * nrows + r], best_v) ? 1 : 0;
                                if (nc != rc[ti]) { tcov[ti] = (uint8_t)(tcov[ti] - rc[ti] + nc); rc[ti] = nc; }
                            }
                            if (best_u < cur_ua) imp = true;
                            u_cur += (best_u - cur_ua);
                        }
                    }
                    if (!imp) break;
                }
                if (u_cur < best_new_u.load(std::memory_order_relaxed)) {
                    #pragma omp critical
                    {
                        if (u_cur < best_new_u.load()) {
                            best_new_u.store(u_cur);
                            for (int r = 0; r < nrows; ++r) best_col[r] = col[r];
                        }
                    }
                }
            }
        }

        int new_u = best_new_u.load();
        int tot_u = (int)cum_uncov.size() + new_u;
        if (tot_u > max_patch_miss) {
            printf("  EXT STOP at k=%d (new_u=%d, tot_u=%d > max_patch_miss=%d)\n", cur_k + 1, new_u, tot_u, max_patch_miss);
            fflush(stdout);
            break;
        }

        int new_c = cur_k;
        for (int r = 0; r < nrows; ++r) cur_M[r].push_back(best_col[r]);
        cur_k++;
        for (int ti = 0; ti < nT1; ++ti) {
            bool cov = false;
            for (int r = 0; r < nrows; ++r)
                if (sp.covers_hp(hps[(size_t)ti * nrows + r], best_col[r])) { cov = true; break; }
            if (!cov) {
                TSet u = tm1[ti]; u.c[t - 1] = (uint16_t)new_c;
                cum_uncov.push_back(u);
            }
        }
        assert((int)cum_uncov.size() == tot_u);

        if (cum_uncov.empty() && !save_cphf_path.empty()) {
            save_cphf_file(save_cphf_path, is_proj, t, q, nrows, cur_k, cur_M);
        }

        std::vector<std::vector<uint8_t>> ext_raw;
        expand_space(sp, cur_M, nrows, cur_k, ext_raw);

        bool any_promising = false;
        for (int out_v : vlist) {
            std::vector<std::vector<uint8_t>> ext_v = (out_v < q) ? fuse_rows(ext_raw, cur_k, out_v, true) : ext_raw;
            int Nb = (int)ext_v.size();
            int lim = btab.get(t, cur_k, out_v, max_N_save + 1);
            if (cum_uncov.empty()) {
                any_promising = true;
                printf("  EXT k=%d v=%d PURE_EXACT (N=%d vs eff=%d)\n", cur_k, out_v, Nb, lim);
                fflush(stdout);
                if (cur_k >= min_k_save && Nb < lim && Nb <= max_N_save) {
                    std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(cur_k) + "_v" + std::to_string(out_v)
                                     + "__N" + std::to_string(Nb) + "_" + tag + "_ext.txt";
                    write_ca_file(fn, ext_v, {}, cur_k);
                    printf("  >>> RECORD_PURE_EXT %s (N=%d < eff=%d, gain=-%d)\n", fn.c_str(), Nb, lim, lim - Nb);
                    fflush(stdout);
                }
            } else {
                if (cur_k < min_k_save) { any_promising = true; continue; }
                if (Nb >= lim + stop_margin) continue;
                int act_u = 0, gsz = 0;
                int allow = std::min(max_N_save, lim + stop_margin) - Nb + 2500;
                auto patch = patch_uncov_v2(t, out_v, cur_k, ext_v, cum_uncov, 16, comp_sec, allow, threads,
                                            base_seed + ext * 7777ULL + out_v * 31ULL, &act_u, &gsz);
                if (patch.empty() && act_u > 0) {
                    printf("  EXT k=%d v=%d PATCH_ABORT (tot_u=%zu lb/greedy > allow=%d vs eff=%d)\n", cur_k, out_v, cum_uncov.size(), allow, lim);
                    fflush(stdout);
                    continue;
                }
                int N_tot = Nb + (int)patch.size();
                printf("  EXT k=%d v=%d PATCHED (tot_u=%zu act=%d greedy=%d -> comp=%zu -> N=%d vs eff=%d)\n",
                       cur_k, out_v, cum_uncov.size(), act_u, gsz, patch.size(), N_tot, lim);
                fflush(stdout);
                if (N_tot <= lim + stop_margin && N_tot <= max_N_save) any_promising = true;
                if (cur_k >= min_k_save && N_tot < lim && N_tot <= max_N_save) {
                    std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(cur_k) + "_v" + std::to_string(out_v)
                                     + "__N" + std::to_string(N_tot) + "_" + tag + "_ep.txt";
                    write_ca_file(fn, ext_v, patch, cur_k);
                    printf("  >>> RECORD_PATCH %s (N=%d < eff=%d, gain=-%d)\n", fn.c_str(), N_tot, lim, lim - N_tot);
                    fflush(stdout);
                }
            }
        }
        if (!any_promising) {
            if (++consec_no_hit >= 2) {
                printf("  EXT STOP at k=%d: exceeded effective bounds on all target alphabets\n", cur_k);
                fflush(stdout);
                break;
            }
        } else {
            consec_no_hit = 0;
        }
    }
    return 0;
}
