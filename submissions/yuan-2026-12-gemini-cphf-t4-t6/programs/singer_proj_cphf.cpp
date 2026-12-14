// singer_proj_cphf.cpp:
//   Unified 16-thread partly-cyclic PROJECTIVE Singer-cycle CPHF(n; k, q, t) over PG(t-1, q)
//   for t in {4, 5, 6} and q in {3, 4, 5, 7, 8, 9, 11, 13, 16}.
//   Uses subgroup of GF(q^t)*/F_q* of order d | L_proj = (q^t - 1)/(q - 1).
//   Automatically detects missed hyperplanes per row to share up to q constant rows!
//   Also saves .pcphf representation and supports Stage 2 hitting-set deletion + Stage 3 extension.
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 singer_proj_cphf.cpp -o singer_proj_cphf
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
#include <string>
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
    uint8_t add[16][16], sub[16][16], mul[16][16], inv[16];
    void init(int q_) {
        q = q_;
        for (int i = 0; i < 16; ++i) { inv[i] = 0; for (int j = 0; j < 16; ++j) add[i][j] = sub[i][j] = mul[i][j] = 0; }
        if (q == 2 || q == 3 || q == 5 || q == 7 || q == 11 || q == 13) {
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

struct ProjHP {
    uint8_t h[6];
    uint8_t dead;
};

struct PG {
    GF gf;
    int t, q, L; // L = (q^t - 1)/(q - 1)
    std::vector<std::array<uint8_t, 6>> pts;

    // Multiply polynomial a(x) by b(x) mod poly(x) of degree t over GF(q)
    void poly_mul(const uint8_t* a, const uint8_t* b, const uint8_t* c, uint8_t* out) const {
        uint8_t pr[12] = {0};
        for (int i = 0; i < t; ++i)
            for (int j = 0; j < t; ++j)
                pr[i + j] = gf.add[pr[i + j]][gf.mul[a[i]][b[j]]];
        for (int deg = 2 * t - 2; deg >= t; --deg) {
            uint8_t coef = pr[deg];
            if (!coef) continue;
            for (int k = 0; k < t; ++k)
                pr[deg - t + k] = gf.sub[pr[deg - t + k]][gf.mul[coef][c[k]]];
            pr[deg] = 0;
        }
        for (int i = 0; i < t; ++i) out[i] = pr[i];
    }

    void poly_pow_x(uint64_t exp, const uint8_t* c, uint8_t* out) const {
        uint8_t base[6] = {0}, res[6] = {0}, tmp[6] = {0};
        res[0] = 1;
        base[1] = 1;
        while (exp > 0) {
            if (exp & 1) { poly_mul(res, base, c, tmp); for (int i = 0; i < t; ++i) res[i] = tmp[i]; }
            poly_mul(base, base, c, tmp); for (int i = 0; i < t; ++i) base[i] = tmp[i];
            exp >>= 1;
        }
        for (int i = 0; i < t; ++i) out[i] = res[i];
    }

    void init(int t_, int q_) {
        t = t_; q = q_;
        gf.init(q);
        uint64_t qt = 1;
        for (int i = 0; i < t; ++i) qt *= q;
        uint64_t ord = qt - 1;
        L = (int)(ord / (q - 1));

        // Prime factors of ord = q^t - 1
        std::vector<uint64_t> primes;
        {
            uint64_t tmp = ord;
            for (uint64_t p = 2; p * p <= tmp; ++p)
                if (tmp % p == 0) { primes.push_back(p); while (tmp % p == 0) tmp /= p; }
            if (tmp > 1) primes.push_back(tmp);
        }

        // Find primitive polynomial x^t + c[t-1]x^{t-1} + ... + c[0]
        // Fast check: x^ord == 1 and x^(ord/p) != 1 for all prime p | ord
        RNG rng(123456789ULL + t * 1000 + q);
        uint8_t c[6] = {0}, out[6] = {0};
        bool ok = false;
        // Deterministic scan first, then random if large
        for (int tries = 0; tries < 200000 && !ok; ++tries) {
            c[0] = (uint8_t)(1 + (tries % (q - 1)));
            if (tries < 5000) {
                int x = tries / (q - 1);
                for (int i = 1; i < t; ++i) { c[i] = (uint8_t)(x % q); x /= q; }
            } else {
                c[0] = (uint8_t)(1 + rng.rand_int(q - 1));
                for (int i = 1; i < t; ++i) c[i] = (uint8_t)rng.rand_int(q);
            }
            poly_pow_x(ord, c, out);
            bool is1 = (out[0] == 1);
            for (int i = 1; i < t; ++i) if (out[i] != 0) is1 = false;
            if (!is1) continue;
            bool prim = true;
            for (uint64_t p : primes) {
                poly_pow_x(ord / p, c, out);
                bool eq1 = (out[0] == 1);
                for (int i = 1; i < t; ++i) if (out[i] != 0) eq1 = false;
                if (eq1) { prim = false; break; }
            }
            if (prim) ok = true;
        }
        assert(ok);

        pts.resize(L);
        uint8_t v[6] = {0}; v[0] = 1;
        for (int i = 0; i < L; ++i) {
            for (int j = 0; j < t; ++j) pts[i][j] = v[j];
            for (int j = t; j < 6; ++j) pts[i][j] = 0;
            uint8_t top = v[t - 1];
            uint8_t nv[6];
            nv[0] = gf.sub[0][gf.mul[c[0]][top]];
            for (int j = 1; j < t; ++j) nv[j] = gf.sub[v[j - 1]][gf.mul[c[j]][top]];
            for (int j = 0; j < t; ++j) v[j] = nv[j];
        }
        // Sanity check: after L steps, v should be a nonzero scalar multiple of (1, 0, ..., 0)
        assert(v[0] != 0);
        for (int j = 1; j < t; ++j) assert(v[j] == 0);
    }

    // Hyperplane normal orthogonal to t-1 vectors p[0..t-2] in F_q^t
    inline ProjHP hyperplane(const int* p) const {
        ProjHP hp; hp.dead = 0;
        for (int i = 0; i < 6; ++i) hp.h[i] = 0;
        int R = t - 1;
        uint8_t M[6][6];
        for (int r = 0; r < R; ++r) {
            const auto& pr = pts[p[r]];
            for (int c = 0; c < t; ++c) M[r][c] = pr[c];
        }
        int piv_col[6]; int pr_row = 0;
        for (int c = 0; c < t && pr_row < R; ++c) {
            int fnd = -1;
            for (int r = pr_row; r < R; ++r) if (M[r][c]) { fnd = r; break; }
            if (fnd < 0) continue;
            if (fnd != pr_row) for (int j = c; j < t; ++j) std::swap(M[fnd][j], M[pr_row][j]);
            uint8_t iv = gf.inv[M[pr_row][c]];
            for (int j = c; j < t; ++j) M[pr_row][j] = gf.mul[M[pr_row][j]][iv];
            for (int r = 0; r < R; ++r) {
                if (r == pr_row || !M[r][c]) continue;
                uint8_t f = M[r][c];
                for (int j = c; j < t; ++j) M[r][j] = gf.sub[M[r][j]][gf.mul[f][M[pr_row][j]]];
            }
            piv_col[pr_row++] = c;
        }
        if (pr_row < R) { hp.dead = 1; return hp; }
        bool is_piv[6] = {false,false,false,false,false,false};
        for (int r = 0; r < R; ++r) is_piv[piv_col[r]] = true;
        int fc = -1;
        for (int c = 0; c < t; ++c) if (!is_piv[c]) { fc = c; break; }
        if (fc < 0) { hp.dead = 1; return hp; }
        hp.h[fc] = 1;
        for (int r = 0; r < R; ++r) hp.h[piv_col[r]] = gf.sub[0][M[r][fc]];
        return hp;
    }

    inline bool covers_hp(const ProjHP& hp, int pt_id) const {
        if (hp.dead) return false;
        const auto& pt = pts[pt_id];
        uint8_t s = 0;
        for (int c = 0; c < t; ++c) s = gf.add[s][gf.mul[hp.h[c]][pt[c]]];
        return s != 0;
    }

    inline bool covers4(int a, int b, int c, int d) const {
        if (a==b||a==c||a==d||b==c||b==d||c==d) return false;
        int p[3] = {a, b, c};
        return covers_hp(hyperplane(p), d);
    }

    inline bool covers_t(const int* p) const {
        for (int i = 0; i < t; ++i) for (int j = i + 1; j < t; ++j) if (p[i] == p[j]) return false;
        return covers_hp(hyperplane(p), p[t - 1]);
    }
};

struct TupleT { uint8_t b[6], j[6]; };

int main(int argc, char** argv) {
    if (argc < 10) {
        fprintf(stderr, "Usage: %s <t> <q> <d> <B> <nrows> <t1_sec> <min_k_save> <threads> <out_dir> [seed]\n", argv[0]);
        return 1;
    }
    int t = atoi(argv[1]), q = atoi(argv[2]), d = atoi(argv[3]), B = atoi(argv[4]), nrows = atoi(argv[5]);
    double t1_sec = atof(argv[6]);
    int min_k_save = atoi(argv[7]), threads = atoi(argv[8]);
    std::string out_dir = argv[9];
    uint64_t base_seed = (argc >= 11) ? strtoull(argv[10], nullptr, 10) : 20261212ULL;
    assert(t >= 4 && t <= 6 && nrows <= 16);

    PG pg; pg.init(t, q);
    int L = pg.L;
    if (L % d != 0) { fprintf(stderr, "d=%d does not divide L_proj=%d\n", d, L); return 1; }
    int step = L / d, k0 = B * d;

    std::vector<int> good_muls;
    for (int m = 1; m < d; ++m) if (std::gcd(m, d) == 1) good_muls.push_back(m);

    // Canonical within-orbit t-tuples (j[0] = 0)
    std::vector<std::array<int, 6>> within_t;
    {
        int cur[6]; cur[0] = 0;
        auto rec = [&](auto&& self, int start, int depth) -> void {
            if (depth == t) {
                std::array<int, 6> base{};
                for (int i = 0; i < t; ++i) base[i] = cur[i];
                bool canon = true;
                for (int si = 1; si < t; ++si) {
                    int sh = cur[si];
                    std::array<int, 6> rot{};
                    for (int i = 0; i < t; ++i) rot[i] = (cur[i] - sh + d) % d;
                    std::sort(rot.begin(), rot.begin() + t);
                    if (rot < base) { canon = false; break; }
                }
                if (canon) within_t.push_back(base);
                return;
            }
            for (int j = start; j <= d - (t - depth); ++j) {
                cur[depth] = j;
                self(self, j + 1, depth + 1);
            }
        };
        rec(rec, 1, 1);
    }

    auto check_within = [&](const std::vector<int>& muls, int limit = 1000000000) -> int {
        int miss = 0;
        int pts_buf[6];
        for (const auto& wt : within_t) {
            bool ok = false;
            for (int r = 0; r < nrows; ++r) {
                pts_buf[0] = 0;
                for (int i = 1; i < t; ++i) pts_buf[i] = (int)(((long long)wt[i] * muls[r] % d) * step);
                if (pg.covers_t(pts_buf)) { ok = true; break; }
            }
            if (!ok) { miss++; if (miss >= limit) return miss; }
        }
        return miss;
    };

    // Canonical cross-orbit t-tuples (at least 2 distinct orbits)
    std::vector<TupleT> xtuples;
    if (B >= 2) {
        int cur[6];
        auto rec = [&](auto&& self, int b1, int start, int depth) -> void {
            if (depth == t) {
                if (cur[t - 1] / d == b1) return; // within-orbit
                bool canon = true;
                std::array<int, 6> base{};
                for (int i = 0; i < t; ++i) base[i] = cur[i];
                for (int si = 1; si < t; ++si) {
                    if (cur[si] / d != b1) break;
                    int sh = cur[si] % d;
                    std::array<int, 6> rot{};
                    for (int i = 0; i < t; ++i) rot[i] = (cur[i] / d) * d + ((cur[i] % d) - sh + d) % d;
                    std::sort(rot.begin(), rot.begin() + t);
                    if (rot < base) { canon = false; break; }
                }
                if (canon) {
                    TupleT tt{};
                    for (int i = 0; i < t; ++i) { tt.b[i] = (uint8_t)(cur[i] / d); tt.j[i] = (uint8_t)(cur[i] % d); }
                    xtuples.push_back(tt);
                }
                return;
            }
            for (int c = start; c <= k0 - (t - depth); ++c) {
                cur[depth] = c;
                self(self, b1, c + 1, depth + 1);
            }
        };
        for (int b1 = 0; b1 < B; ++b1) {
            cur[0] = b1 * d;
            rec(rec, b1, b1 * d + 1, 1);
        }
    }

    std::vector<std::vector<int>> orbit_x(B);
    for (int qi = 0; qi < (int)xtuples.size(); ++qi) {
        const auto& xr = xtuples[qi];
        for (int i = 0; i < t; ++i) {
            bool dup = false;
            for (int p = 0; p < i; ++p) if (xr.b[p] == xr.b[i]) dup = true;
            if (!dup) orbit_x[xr.b[i]].push_back(qi);
        }
    }

    auto t0 = std::chrono::steady_clock::now();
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
        int nQ = (int)xtuples.size();
        std::vector<uint8_t> row_cov((size_t)nrows * nQ, 0), tot_cov(nQ, 0);
        std::vector<int> active; active.reserve(8192);
        std::vector<ProjHP> active_hp; active_hp.reserve(8192);
        std::vector<int> active_sh; active_sh.reserve(8192);
        std::vector<int> active_multi; active_multi.reserve(2048);

        auto pick_muls = [&]() -> int {
            int bm = 1000000000;
            std::vector<int> best_m(nrows, 1);
            int max_tries = (B == 1) ? 40000 : 1500;
            // Random + coordinate descent on muls!
            muls[0] = 1;
            for (int r = 1; r < nrows; ++r) muls[r] = good_muls[rng.rand_int((uint32_t)good_muls.size())];
            bm = check_within(muls);
            best_m = muls;
            if (bm > 0 && B == 1) {
                // Coordinate descent on muls!
                for (int pass = 0; pass < 3 && bm > 0; ++pass) {
                    bool imp = false;
                    for (int r = 1; r < nrows && bm > 0; ++r) {
                        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                        int orig = muls[r];
                        for (int m : good_muls) {
                            muls[r] = m;
                            int wm = check_within(muls, bm);
                            if (wm < bm) { bm = wm; best_m = muls; orig = m; imp = true; if (bm == 0) break; }
                        }
                        muls[r] = orig;
                    }
                    if (!imp) break;
                }
            }
            for (int tries = 0; tries < max_tries && bm > 0; ++tries) {
                if ((tries & 63) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                if (found.load(std::memory_order_relaxed)) break;
                muls[0] = 1;
                for (int r = 1; r < nrows; ++r) muls[r] = good_muls[rng.rand_int((uint32_t)good_muls.size())];
                int wm = check_within(muls, bm);
                if (wm < bm) { bm = wm; best_m = muls; if (bm == 0) break; }
            }
            muls = best_m;
            return bm;
        };

        auto rebuild_cov = [&]() -> int {
            std::fill(tot_cov.begin(), tot_cov.end(), 0);
            int pts_buf[6];
            for (int r = 0; r < nrows; ++r) {
                uint8_t* rc = &row_cov[(size_t)r * nQ];
                int m = muls[r]; const auto& orow = offs[r];
                for (int qi = 0; qi < nQ; ++qi) {
                    const auto& xr = xtuples[qi];
                    for (int i = 0; i < t; ++i)
                        pts_buf[i] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                    uint8_t c = pg.covers_t(pts_buf) ? 1 : 0;
                    rc[qi] = c; tot_cov[qi] += c;
                }
            }
            int miss = 0;
            for (int qi = 0; qi < nQ; ++qi) if (tot_cov[qi] == 0) miss++;
            return miss;
        };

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
            for (int r = 0; r < nrows; ++r) {
                offs[r][0] = 0;
                for (int b = 1; b < B; ++b) offs[r][b] = (int)rng.rand_int(L);
            }
            int cur_miss = wm * B + rebuild_cov();
            if (cur_miss < global_best) {
                #pragma omp critical
                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
            }
            if (cur_miss == 0) { found.store(true); break; }

            std::vector<int> vtabu((size_t)nrows * B * L, 0);
            int step_cnt = 0, no_imp = 0;
            int cstep = (L <= 400) ? 1 : ((L + 399) / 400);
            int pts_buf[6];

            for (int sweep = 0; sweep < 50 && !found.load(std::memory_order_relaxed); ++sweep) {
                if ((sweep & 3) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                if (no_imp == 0) {
                    bool imp = false;
                    int nvars = nrows * (B - 1);
                    std::vector<int> order(nvars); std::iota(order.begin(), order.end(), 0);
                    for (int i = nvars - 1; i > 0; --i) std::swap(order[i], order[rng.rand_int(i + 1)]);
                    for (int vid : order) {
                        int r = vid / (B - 1), b = 1 + (vid % (B - 1));
                        uint8_t* rc = &row_cov[(size_t)r * nQ];
                        int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                        active.clear(); active_hp.clear(); active_sh.clear(); active_multi.clear();
                        int cur_ua = 0;
                        for (int qi : orbit_x[b]) {
                            if (tot_cov[qi] != rc[qi]) continue;
                            if (rc[qi] == 0) cur_ua++;
                            const auto& xr = xtuples[qi];
                            int cnt_b = 0, b_idx = -1;
                            for (int i = 0; i < t; ++i) if (xr.b[i] == b) { cnt_b++; b_idx = i; }
                            if (cnt_b == 1) {
                                int oi = 0;
                                for (int i = 0; i < t; ++i) if (i != b_idx)
                                    pts_buf[oi++] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                active.push_back(qi);
                                active_hp.push_back(pg.hyperplane(pts_buf));
                                active_sh.push_back((int)((long long)xr.j[b_idx] * m % d) * step);
                            } else {
                                active_multi.push_back(qi);
                            }
                        }
                        if (active.empty() && active_multi.empty()) continue;
                        int best_u = 1000000000, best_cnt = 0, best_v = old_val;
                        int coff = (cstep > 1) ? (int)rng.rand_int(cstep) : 0;
                        int nA = (int)active.size();
                        for (int cand = coff; cand < L; cand += cstep) {
                            int u = 0;
                            for (int ai = 0; ai < nA; ++ai) {
                                int pt = cand + active_sh[ai]; if (pt >= L) pt -= L;
                                if (!pg.covers_hp(active_hp[ai], pt)) { u++; if (u > best_u) break; }
                            }
                            if (u <= best_u) {
                                for (int qi : active_multi) {
                                    const auto& xr = xtuples[qi];
                                    for (int i = 0; i < t; ++i) {
                                        int base = (xr.b[i] == b) ? cand : orow[xr.b[i]];
                                        pts_buf[i] = (base + (int)((long long)xr.j[i] * m % d) * step) % L;
                                    }
                                    if (!pg.covers_t(pts_buf)) { u++; if (u > best_u) break; }
                                }
                            }
                            if (u < best_u) { best_u = u; best_v = cand; best_cnt = 1; }
                            else if (u == best_u && rng.rand_int(++best_cnt) == 0) best_v = cand;
                        }
                        if (best_v != old_val && best_u <= cur_ua) {
                            offs[r][b] = best_v;
                            for (int qi : orbit_x[b]) {
                                const auto& xr = xtuples[qi];
                                for (int i = 0; i < t; ++i)
                                    pts_buf[i] = (offs[r][xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                uint8_t nc = pg.covers_t(pts_buf) ? 1 : 0;
                                if (nc != rc[qi]) { tot_cov[qi] = (uint8_t)(tot_cov[qi] - rc[qi] + nc); rc[qi] = nc; }
                            }
                            int delta = best_u - cur_ua;
                            cur_miss += delta;
                            if (delta < 0) imp = true;
                            if (cur_miss < global_best) {
                                #pragma omp critical
                                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                            }
                            if (cur_miss == 0) { found.store(true); break; }
                        }
                    }
                    if (!imp) no_imp = 1;
                } else {
                    std::vector<int> mlist;
                    for (int qi = 0; qi < nQ; ++qi) if (tot_cov[qi] == 0) mlist.push_back(qi);
                    if (mlist.empty()) break;
                    const auto& pqr = xtuples[mlist[rng.rand_int((uint32_t)mlist.size())]];
                    int best_delta = 1000000000, best_r = -1, best_b = -1, best_v = -1, best_cnt = 0;
                    for (int bi = 0; bi < t; ++bi) {
                        int b = pqr.b[bi];
                        if (b == 0) continue;
                        bool dup = false; for (int p = 0; p < bi; ++p) if (pqr.b[p] == b) dup = true;
                        if (dup) continue;
                        for (int r = 0; r < nrows; ++r) {
                            uint8_t* rc = &row_cov[(size_t)r * nQ];
                            int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                            active.clear(); active_hp.clear(); active_sh.clear(); active_multi.clear();
                            int cur_ua = 0;
                            for (int qi : orbit_x[b]) {
                                if (tot_cov[qi] != rc[qi]) continue;
                                if (rc[qi] == 0) cur_ua++;
                                const auto& xr = xtuples[qi];
                                int cnt_b = 0, b_idx = -1;
                                for (int i = 0; i < t; ++i) if (xr.b[i] == b) { cnt_b++; b_idx = i; }
                                if (cnt_b == 1) {
                                    int oi = 0;
                                    for (int i = 0; i < t; ++i) if (i != b_idx)
                                        pts_buf[oi++] = (orow[xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                                    active.push_back(qi);
                                    active_hp.push_back(pg.hyperplane(pts_buf));
                                    active_sh.push_back((int)((long long)xr.j[b_idx] * m % d) * step);
                                } else active_multi.push_back(qi);
                            }
                            int nA = (int)active.size();
                            int coff = (cstep > 1) ? (int)rng.rand_int(cstep) : 0;
                            for (int cand = coff; cand < L; cand += cstep) {
                                if (cand == old_val) continue;
                                int u = 0;
                                for (int ai = 0; ai < nA; ++ai) {
                                    int pt = cand + active_sh[ai]; if (pt >= L) pt -= L;
                                    if (!pg.covers_hp(active_hp[ai], pt)) { u++; if (u - cur_ua > best_delta) break; }
                                }
                                if (u - cur_ua <= best_delta) {
                                    for (int qi : active_multi) {
                                        const auto& xr = xtuples[qi];
                                        for (int i = 0; i < t; ++i) {
                                            int base = (xr.b[i] == b) ? cand : orow[xr.b[i]];
                                            pts_buf[i] = (base + (int)((long long)xr.j[i] * m % d) * step) % L;
                                        }
                                        if (!pg.covers_t(pts_buf)) { u++; if (u - cur_ua > best_delta) break; }
                                    }
                                }
                                int delta = u - cur_ua;
                                bool is_tabu = (vtabu[((size_t)r * B + b) * L + cand] > step_cnt);
                                if (is_tabu && cur_miss + delta >= global_best) continue;
                                if (delta < best_delta) { best_delta = delta; best_r = r; best_b = b; best_v = cand; best_cnt = 1; }
                                else if (delta == best_delta && rng.rand_int(++best_cnt) == 0) { best_r = r; best_b = b; best_v = cand; }
                            }
                        }
                    }
                    if (best_r >= 0) {
                        int old_val = offs[best_r][best_b];
                        vtabu[((size_t)best_r * B + best_b) * L + old_val] = step_cnt + 5 + (int)rng.rand_int(10);
                        step_cnt++;
                        offs[best_r][best_b] = best_v;
                        uint8_t* rc = &row_cov[(size_t)best_r * nQ];
                        int m = muls[best_r];
                        for (int qi : orbit_x[best_b]) {
                            const auto& xr = xtuples[qi];
                            for (int i = 0; i < t; ++i)
                                pts_buf[i] = (offs[best_r][xr.b[i]] + (int)((long long)xr.j[i] * m % d) * step) % L;
                            uint8_t nc = pg.covers_t(pts_buf) ? 1 : 0;
                            if (nc != rc[qi]) { tot_cov[qi] = (uint8_t)(tot_cov[qi] - rc[qi] + nc); rc[qi] = nc; }
                        }
                        cur_miss += best_delta;
                        if (cur_miss < global_best) {
                            #pragma omp critical
                            { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                            no_imp = 1;
                        } else no_imp++;
                        if (no_imp > 25) break;
                    } else break;
                }
            }
        }
    }

    if (best_muls.empty()) { printf("PROJ_FAIL t=%d q=%d d=%d B=%d n=%d\n", t, q, d, B, nrows); return 1; }

    // Unfold best projective CPHF
    std::vector<std::vector<int>> cphf(nrows, std::vector<int>(k0));
    for (int r = 0; r < nrows; ++r)
        for (int b = 0; b < B; ++b)
            for (int j = 0; j < d; ++j)
                cphf[r][b * d + j] = (best_offs[r][b] + (int)((long long)j * best_muls[r] % d) * step) % L;

    // Exact scan of all C(k0, t) tuples (parallel over c0)
    struct UT { uint16_t c[6]; };
    std::vector<UT> uncov;
    #pragma omp parallel num_threads(threads)
    {
        std::vector<UT> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int c0 = 0; c0 <= k0 - t; ++c0) {
            int cur[6]; cur[0] = c0;
            auto rec = [&](auto&& self, int start, int depth) -> void {
                if (depth == t - 1) {
                    ProjHP hps[16];
                    int pbuf[6];
                    for (int r = 0; r < nrows; ++r) {
                        for (int i = 0; i < t - 1; ++i) pbuf[i] = cphf[r][cur[i]];
                        hps[r] = pg.hyperplane(pbuf);
                    }
                    for (int cl = start; cl < k0; ++cl) {
                        bool ok = false;
                        for (int r = 0; r < nrows; ++r) if (pg.covers_hp(hps[r], cphf[r][cl])) { ok = true; break; }
                        if (!ok) {
                            UT u{}; for (int i = 0; i < t - 1; ++i) u.c[i] = (uint16_t)cur[i]; u.c[t - 1] = (uint16_t)cl;
                            loc.push_back(u);
                        }
                    }
                    return;
                }
                for (int c = start; c <= k0 - (t - depth); ++c) {
                    cur[depth] = c;
                    self(self, c + 1, depth + 1);
                }
            };
            rec(rec, c0 + 1, 1);
        }
        #pragma omp critical
        { uncov.insert(uncov.end(), loc.begin(), loc.end()); }
    }

    // Stage 2: Minimum hitting-set column deletion
    std::vector<uint8_t> best_keep(k0, 1);
    int best_k = k0;
    if (!uncov.empty()) {
        best_k = 0;
        RNG hrng(base_seed + 999);
        int ntrials = (uncov.size() < 5000) ? 200 : 40;
        for (int trial = 0; trial < ntrials; ++trial) {
            std::vector<uint8_t> alive(k0, 1);
            std::vector<uint8_t> u_alive(uncov.size(), 1);
            int rem_u = (int)uncov.size(), kept = k0;
            while (rem_u > 0) {
                std::vector<int> deg(k0, 0);
                for (size_t i = 0; i < uncov.size(); ++i) {
                    if (!u_alive[i]) continue;
                    for (int j = 0; j < t; ++j) deg[uncov[i].c[j]]++;
                }
                int max_d = 0, pick = -1, cnt = 0;
                for (int c = 0; c < k0; ++c) {
                    if (!alive[c] || deg[c] == 0) continue;
                    if (deg[c] > max_d) { max_d = deg[c]; pick = c; cnt = 1; }
                    else if (deg[c] == max_d && hrng.rand_int(++cnt) == 0) pick = c;
                }
                if (pick < 0) break;
                alive[pick] = 0; kept--;
                for (size_t i = 0; i < uncov.size(); ++i) {
                    if (!u_alive[i]) continue;
                    for (int j = 0; j < t; ++j) if (uncov[i].c[j] == pick) { u_alive[i] = 0; rem_u--; break; }
                }
            }
            if (kept > best_k) { best_k = kept; best_keep = alive; }
        }
    }

    std::vector<std::vector<int>> kept(nrows);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < k0; ++c)
            if (best_keep[c]) kept[r].push_back(cphf[r][c]);
    int k_cur = (int)kept[0].size();

    // Check missed hyperplanes per row to maximize shared constant rows!
    // Each row r that misses some hyperplane y_r can be rescaled so dot(pt, y_r) = 1 for all c,
    // hence generating all q constant rows (x_0, ..., x_0) when x = x_0 * y_r!
    std::vector<int> miss_hp(nrows, -1);
    int n_aff_rows = 0;
    for (int r = 0; r < nrows; ++r) {
        for (int y = 0; y < L; ++y) {
            const auto& yv = pg.pts[y];
            bool avoids = true;
            for (int c = 0; c < k_cur; ++c) {
                const auto& pv = pg.pts[kept[r][c]];
                uint8_t s = 0;
                for (int i = 0; i < t; ++i) s = pg.gf.add[s][pg.gf.mul[yv[i]][pv[i]]];
                if (s == 0) { avoids = false; break; }
            }
            if (avoids) { miss_hp[r] = y; n_aff_rows++; break; }
        }
    }

    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    int saved_const = (n_aff_rows >= 2) ? (n_aff_rows - 1) * (q - 1) : 0;
    int N = nrows * (qt - 1) + 1 - saved_const;

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("PROJ t=%d q=%d d=%d B=%d n=%d | s1_miss=%d uncov=%zu kept=%d aff_rows=%d N=%d min_save=%d [%.2fs]\n",
           t, q, d, B, nrows, global_best, uncov.size(), k_cur, n_aff_rows, N, min_k_save, dt);
    fflush(stdout);

    if (k_cur < min_k_save) return 1;

    // Exact verification of kept CPHF
    std::atomic<bool> bad(false);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c0 = 0; c0 <= k_cur - t; ++c0) {
        if (bad.load(std::memory_order_relaxed)) continue;
        int cur[6]; cur[0] = c0;
        auto rec = [&](auto&& self, int start, int depth) -> void {
            if (bad.load(std::memory_order_relaxed)) return;
            if (depth == t - 1) {
                ProjHP hps[16]; int pbuf[6];
                for (int r = 0; r < nrows; ++r) {
                    for (int i = 0; i < t - 1; ++i) pbuf[i] = kept[r][cur[i]];
                    hps[r] = pg.hyperplane(pbuf);
                }
                for (int cl = start; cl < k_cur; ++cl) {
                    bool ok = false;
                    for (int r = 0; r < nrows; ++r) if (pg.covers_hp(hps[r], kept[r][cl])) { ok = true; break; }
                    if (!ok) { bad.store(true); return; }
                }
                return;
            }
            for (int c = start; c <= k_cur - (t - depth); ++c) {
                cur[depth] = c;
                self(self, c + 1, depth + 1);
            }
        };
        rec(rec, c0 + 1, 1);
    }
    if (bad.load()) { fprintf(stderr, "PROJ VERIFY FAIL!\n"); return 2; }

    // Write expanded CA!
    // First write all-zero row (or q constant rows if n_aff_rows >= 2)
    std::string out_path = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(k_cur) + "_v" + std::to_string(q) + "__N" + std::to_string(N) + ".txt";
    std::ofstream f(out_path);
    int n_written = 0;
    if (n_aff_rows >= 2) {
        for (int x0 = 0; x0 < q; ++x0) {
            for (int c = 0; c < k_cur; ++c) { if (c) f << ' '; f << x0; }
            f << '\n'; n_written++;
        }
    } else {
        for (int c = 0; c < k_cur; ++c) { if (c) f << ' '; f << 0; }
        f << '\n'; n_written++;
    }

    for (int r = 0; r < nrows; ++r) {
        // Prepare rescaled vectors for row r
        std::vector<std::array<uint8_t, 6>> rvecs(k_cur);
        bool is_aff = (n_aff_rows >= 2 && miss_hp[r] >= 0);
        if (is_aff) {
            // Find invertible basis with basis[0] = y_r = pg.pts[miss_hp[r]]
            uint8_t Bmat[6][6] = {{0}};
            for (int j = 0; j < t; ++j) Bmat[0][j] = pg.pts[miss_hp[r]][j];
            // Complete to full basis of F_q^t using standard basis vectors
            int piv_c = -1;
            for (int j = 0; j < t; ++j) if (Bmat[0][j]) { piv_c = j; break; }
            int brow = 1;
            for (int j = 0; j < t; ++j) {
                if (j == piv_c) continue;
                Bmat[brow++][j] = 1;
            }
            // For each column c, new vector u_c[j] = dot(pt_c, Bmat[j]) * inv(dot(pt_c, Bmat[0]))
            // So u_c[0] = 1 identically!
            for (int c = 0; c < k_cur; ++c) {
                const auto& pv = pg.pts[kept[r][c]];
                uint8_t d0 = 0;
                for (int i = 0; i < t; ++i) d0 = pg.gf.add[d0][pg.gf.mul[pv[i]][Bmat[0][i]]];
                uint8_t iv = pg.gf.inv[d0];
                rvecs[c][0] = 1;
                for (int b = 1; b < t; ++b) {
                    uint8_t db = 0;
                    for (int i = 0; i < t; ++i) db = pg.gf.add[db][pg.gf.mul[pv[i]][Bmat[b][i]]];
                    rvecs[c][b] = pg.gf.mul[db][iv];
                }
            }
            // Emit all x with (x_1, ..., x_{t-1}) != (0, ..., 0)
            int Psub = qt / q;
            for (int xi = 1; xi < Psub; ++xi) {
                uint8_t xv[6]; int tmp = xi;
                for (int b = 1; b < t; ++b) { xv[b] = (uint8_t)(tmp % q); tmp /= q; }
                for (int x0 = 0; x0 < q; ++x0) {
                    for (int c = 0; c < k_cur; ++c) {
                        uint8_t val = (uint8_t)x0;
                        for (int b = 1; b < t; ++b) val = pg.gf.add[val][pg.gf.mul[rvecs[c][b]][xv[b]]];
                        if (c) f << ' '; f << (int)val;
                    }
                    f << '\n'; n_written++;
                }
            }
        } else {
            for (int c = 0; c < k_cur; ++c) rvecs[c] = pg.pts[kept[r][c]];
            for (int xi = 1; xi < qt; ++xi) {
                uint8_t xv[6]; int tmp = xi;
                for (int b = 0; b < t; ++b) { xv[b] = (uint8_t)(tmp % q); tmp /= q; }
                for (int c = 0; c < k_cur; ++c) {
                    uint8_t val = 0;
                    for (int b = 0; b < t; ++b) val = pg.gf.add[val][pg.gf.mul[rvecs[c][b]][xv[b]]];
                    if (c) f << ' '; f << (int)val;
                }
                f << '\n'; n_written++;
            }
        }
    }
    assert(n_written == N);
    printf("  SAVED_VALID %s (%d x %d)\n", out_path.c_str(), N, k_cur);
    fflush(stdout);
    return 0;
}
