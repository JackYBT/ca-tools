// fps_regen.cpp: rebuild an fps_v2 output array from its record (the CPHF matrix fps_v2 found,
// in fps_v2's own CPHF_V2 save format, plus the patch rows it appended).
// The finite-field, point-space, expand_space and fuse_rows code below is copied unchanged
// from programs/fps_v2.cpp, so the rows are produced exactly as fps_v2 wrote them
// (write_ca_file: expanded [and fused] CPHF rows, then the patch rows).
// Build: c++ -O2 -std=c++17 -o fps_regen fps_regen.cpp
// Usage: fps_regen RECORD [OUT]      (RECORD may be '-' for stdin; OUT defaults to stdout)
// Record format:
//   FPSREC <aff|proj> <t> <q> <out_v>
//   CPHF_V2 <proj 0/1> <t> <q> <nrows> <k>      followed by nrows lines of k point ids
//   PATCH <m>                                   followed by m rows of k symbols
// If out_v < q the expanded rows are fused as fps_v2 does (symbols >= out_v -> 0, all-zero
// row dropped, rows sorted and de-duplicated) before the patch rows are appended.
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

#include <iostream>
int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s RECORD [OUT]\n", argv[0]); return 2; }
    std::ifstream fin; std::istream* in = &std::cin;
    if (std::string(argv[1]) != "-") { fin.open(argv[1]); if (!fin) { fprintf(stderr, "cannot open %s\n", argv[1]); return 1; } in = &fin; }
    std::string tok, mode; int t, q, out_v;
    *in >> tok >> mode >> t >> q >> out_v;
    if (tok != "FPSREC") { fprintf(stderr, "bad record header\n"); return 1; }
    int pj, t2, q2, nrows, k;
    *in >> tok >> pj >> t2 >> q2 >> nrows >> k;
    if (tok != "CPHF_V2" || t2 != t || q2 != q || (pj != 0) != (mode == "proj")) { fprintf(stderr, "bad CPHF header\n"); return 1; }
    std::vector<std::vector<int>> M(nrows, std::vector<int>(k));
    for (int r = 0; r < nrows; ++r) for (int c = 0; c < k; ++c) *in >> M[r][c];
    int m; *in >> tok >> m;
    if (tok != "PATCH") { fprintf(stderr, "bad PATCH header\n"); return 1; }
    std::vector<std::vector<uint8_t>> patch(m, std::vector<uint8_t>(k));
    for (int i = 0; i < m; ++i) for (int c = 0; c < k; ++c) { int x; *in >> x; patch[i][c] = (uint8_t)x; }
    if (!*in) { fprintf(stderr, "truncated record\n"); return 1; }
    Space sp; sp.init(mode == "proj", t, q);
    std::vector<std::vector<uint8_t>> raw;
    expand_space(sp, M, nrows, k, raw);
    std::vector<std::vector<uint8_t>> base = (out_v < q) ? fuse_rows(raw, k, out_v, true) : raw;
    std::string outp = argc > 2 ? argv[2] : "/dev/stdout";
    write_ca_file(outp, base, patch, k);
    return 0;
}
