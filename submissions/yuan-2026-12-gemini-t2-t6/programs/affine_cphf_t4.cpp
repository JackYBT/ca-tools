// affine_cphf_t4.cpp:
//   Partly-cyclic AFFINE CPHF(n; k, q, 4) over AG(3, q) yielding CA(n*(q^4 - q) + q; 4, k, q)!
//   Uses cyclic subgroup of GF(q^3)* of order d | (q^3 - 1) acting on AG(3,q)\{0}:
//   Stage 1: 16-thread fast-restart coordinate-descent + missing-quad tabu over B orbits of length d.
//   Stage 2: Exact C(k0,4) uncovered scan + minimum-hitting-set column deletion -> 0 uncovered quads.
//   Stage 3: Parallel greedy random column extension over all q^3 points of AG(3,q) (incl. origin).
//   Stage 4: Exact C(k,4) verification + CA(n*(q^4-q)+q; 4, k, q) output.
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 affine_cphf_t4.cpp -o affine_cphf_t4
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
};

struct GF {
    int q;
    int add[16][16], sub[16][16], mul[16][16], inv[16];
    void init(int q_) {
        q = q_;
        for (int i = 0; i < 16; ++i) { inv[i] = 0; for (int j = 0; j < 16; ++j) add[i][j] = sub[i][j] = mul[i][j] = 0; }
        if (q == 3 || q == 5 || q == 7 || q == 11 || q == 13) {
            for (int a = 0; a < q; ++a)
                for (int b = 0; b < q; ++b) {
                    add[a][b] = (a + b) % q;
                    sub[a][b] = (a - b + q) % q;
                    mul[a][b] = (a * b) % q;
                }
        } else {
            int p = 2, m = 2; std::vector<int> poly;
            if (q == 4) { p = 2; m = 2; poly = {1, 1, 1}; }
            else if (q == 8) { p = 2; m = 3; poly = {1, 1, 0, 1}; }
            else if (q == 9) { p = 3; m = 2; poly = {1, 0, 1}; }
            else { fprintf(stderr, "Unsupported q=%d\n", q); exit(1); }
            auto to_v = [&](int x) { std::vector<int> v(m); for (int i = 0; i < m; ++i) { v[i] = x % p; x /= p; } return v; };
            auto from_v = [&](const std::vector<int>& v) { int x = 0; for (int i = m - 1; i >= 0; --i) x = x * p + v[i]; return x; };
            std::vector<std::vector<int>> vs(q);
            for (int i = 0; i < q; ++i) vs[i] = to_v(i);
            for (int i = 0; i < q; ++i)
                for (int j = 0; j < q; ++j) {
                    std::vector<int> s(m), d(m);
                    for (int t = 0; t < m; ++t) { s[t] = (vs[i][t] + vs[j][t]) % p; d[t] = (vs[i][t] - vs[j][t] + p) % p; }
                    add[i][j] = from_v(s); sub[i][j] = from_v(d);
                    std::vector<int> pr(2 * m, 0);
                    for (int a = 0; a < m; ++a) for (int b = 0; b < m; ++b) pr[a + b] = (pr[a + b] + vs[i][a] * vs[j][b]) % p;
                    for (int deg = 2 * m - 1; deg >= m; --deg) {
                        int c = pr[deg];
                        if (c) for (int t = 0; t <= m; ++t) pr[deg - m + t] = (pr[deg - m + t] - c * poly[t] % p + p) % p;
                    }
                    pr.resize(m); mul[i][j] = from_v(pr);
                }
        }
        for (int a = 1; a < q; ++a) {
            for (int b = 1; b < q; ++b) if (mul[a][b] == 1) { inv[a] = b; break; }
            assert(inv[a] != 0);
        }
    }
};

struct AG3 {
    GF gf;
    int q, L, P; // L = q^3 - 1, P = q^3 (pts[L] = origin {0,0,0})
    std::vector<std::array<uint8_t, 3>> pts; // (b, c, d); implicit leading 1
    void init(int q_) {
        q = q_; gf.init(q); L = q * q * q - 1; P = q * q * q;
        bool ok = false; int bc0 = 0, bc1 = 0, bc2 = 0;
        for (int c0 = 1; c0 < q && !ok; ++c0)
            for (int c1 = 0; c1 < q && !ok; ++c1)
                for (int c2 = 0; c2 < q && !ok; ++c2) {
                    int v0 = 1, v1 = 0, v2 = 0; bool good = true;
                    for (int step = 1; step <= L; ++step) {
                        int nv0 = gf.sub[0][gf.mul[c0][v2]];
                        int nv1 = gf.sub[v0][gf.mul[c1][v2]];
                        int nv2 = gf.sub[v1][gf.mul[c2][v2]];
                        v0 = nv0; v1 = nv1; v2 = nv2;
                        if (step < L && v0 == 1 && v1 == 0 && v2 == 0) { good = false; break; }
                    }
                    if (good && v0 == 1 && v1 == 0 && v2 == 0) { bc0 = c0; bc1 = c1; bc2 = c2; ok = true; }
                }
        assert(ok);
        pts.resize(P);
        int v0 = 1, v1 = 0, v2 = 0;
        for (int i = 0; i < L; ++i) {
            pts[i] = {(uint8_t)v0, (uint8_t)v1, (uint8_t)v2};
            int nv0 = gf.sub[0][gf.mul[bc0][v2]];
            int nv1 = gf.sub[v0][gf.mul[bc1][v2]];
            int nv2 = gf.sub[v1][gf.mul[bc2][v2]];
            v0 = nv0; v1 = nv1; v2 = nv2;
        }
        pts[L] = {0, 0, 0};
    }
    inline bool covers(int a, int b, int c, int d) const {
        if (a == b || a == c || a == d || b == c || b == d || c == d) return false;
        const auto& A = pts[a]; const auto& B = pts[b];
        const auto& C = pts[c]; const auto& D = pts[d];
        int u0 = gf.sub[B[0]][A[0]], u1 = gf.sub[B[1]][A[1]], u2 = gf.sub[B[2]][A[2]];
        int v0 = gf.sub[C[0]][A[0]], v1 = gf.sub[C[1]][A[1]], v2 = gf.sub[C[2]][A[2]];
        int w0 = gf.sub[D[0]][A[0]], w1 = gf.sub[D[1]][A[1]], w2 = gf.sub[D[2]][A[2]];
        int n0 = gf.sub[gf.mul[u1][v2]][gf.mul[u2][v1]];
        int n1 = gf.sub[gf.mul[u2][v0]][gf.mul[u0][v2]];
        int n2 = gf.sub[gf.mul[u0][v1]][gf.mul[u1][v0]];
        int det = gf.add[gf.add[gf.mul[n0][w0]][gf.mul[n1][w1]]][gf.mul[n2][w2]];
        return det != 0;
    }
    inline std::array<uint8_t, 3> normal3(int a, int b, int c) const {
        const auto& A = pts[a]; const auto& B = pts[b]; const auto& C = pts[c];
        int u0 = gf.sub[B[0]][A[0]], u1 = gf.sub[B[1]][A[1]], u2 = gf.sub[B[2]][A[2]];
        int v0 = gf.sub[C[0]][A[0]], v1 = gf.sub[C[1]][A[1]], v2 = gf.sub[C[2]][A[2]];
        int n0 = gf.sub[gf.mul[u1][v2]][gf.mul[u2][v1]];
        int n1 = gf.sub[gf.mul[u2][v0]][gf.mul[u0][v2]];
        int n2 = gf.sub[gf.mul[u0][v1]][gf.mul[u1][v0]];
        return {(uint8_t)n0, (uint8_t)n1, (uint8_t)n2};
    }
    inline bool covers_with_normal(int a, const std::array<uint8_t, 3>& n, int d) const {
        if ((n[0] | n[1] | n[2]) == 0) return false;
        const auto& A = pts[a]; const auto& D = pts[d];
        int w0 = gf.sub[D[0]][A[0]], w1 = gf.sub[D[1]][A[1]], w2 = gf.sub[D[2]][A[2]];
        int det = gf.add[gf.add[gf.mul[n[0]][w0]][gf.mul[n[1]][w1]]][gf.mul[n[2]][w2]];
        return det != 0;
    }
};

struct Quad { uint8_t b1, b2, b3, b4, j2, j3, j4; };
struct U4 { uint16_t a, b, c, d; };

int main(int argc, char** argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <q> <d> <B> <nrows> <t1_sec> <min_k_save> <threads> <out_dir> [seed]\n", argv[0]);
        return 1;
    }
    int q = atoi(argv[1]);
    int d = atoi(argv[2]);
    int B = atoi(argv[3]);
    int nrows = atoi(argv[4]);
    double t1_sec = atof(argv[5]);
    int min_k_save = atoi(argv[6]);
    int threads = atoi(argv[7]);
    std::string out_dir = argv[8];
    uint64_t base_seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 20261212ULL;

    AG3 ag; ag.init(q);
    int L = ag.L, P = ag.P; assert(L % d == 0);
    int step = L / d, k0 = B * d;

    std::vector<int> good_muls;
    for (int m = 1; m < d; ++m) if (std::gcd(m, d) == 1) good_muls.push_back(m);

    // Canonical within-orbit quads (b1=b2=b3=b4=0, j1=0)
    std::vector<std::array<int, 3>> within_quads;
    for (int j2 = 1; j2 < d; ++j2)
        for (int j3 = j2 + 1; j3 < d; ++j3)
            for (int j4 = j3 + 1; j4 < d; ++j4) {
                std::array<int, 4> base = {0, j2, j3, j4};
                bool canon = true;
                for (int sh : {j2, j3, j4}) {
                    std::array<int, 4> rot = {(0 - sh + d) % d, (j2 - sh + d) % d, (j3 - sh + d) % d, (j4 - sh + d) % d};
                    std::sort(rot.begin(), rot.end());
                    if (rot < base) { canon = false; break; }
                }
                if (canon) within_quads.push_back({j2, j3, j4});
            }

    auto check_within = [&](const std::vector<int>& muls) -> int {
        int miss = 0;
        for (const auto& wq : within_quads) {
            bool ok = false;
            for (int r = 0; r < nrows; ++r) {
                int p2 = (int)(((long long)wq[0] * muls[r] % d) * step);
                int p3 = (int)(((long long)wq[1] * muls[r] % d) * step);
                int p4 = (int)(((long long)wq[2] * muls[r] % d) * step);
                if (ag.covers(0, p2, p3, p4)) { ok = true; break; }
            }
            if (!ok) miss++;
        }
        return miss;
    };

    // Enumerate all canonical cross-orbit quads (at least 2 distinct orbits)
    std::vector<Quad> quads;
    if (B >= 2) {
        for (int b1 = 0; b1 < B; ++b1) {
            int c1 = b1 * d; // j1 = 0
            for (int c2 = c1 + 1; c2 < k0; ++c2) {
                int b2 = c2 / d, j2 = c2 % d;
                for (int c3 = c2 + 1; c3 < k0; ++c3) {
                    int b3 = c3 / d, j3 = c3 % d;
                    for (int c4 = c3 + 1; c4 < k0; ++c4) {
                        int b4 = c4 / d, j4 = c4 % d;
                        if (b1 == b4) continue; // within-orbit already handled
                        // Check canonical under shifts moving another element of orbit b1 to j=0
                        bool canon = true;
                        std::array<int, 4> base = {c1, c2, c3, c4};
                        int shs[3], nsh = 0;
                        if (b2 == b1) shs[nsh++] = j2;
                        if (b3 == b1) shs[nsh++] = j3;
                        for (int si = 0; si < nsh; ++si) {
                            int sh = shs[si];
                            std::array<int, 4> rot = {
                                b1 * d + (0 - sh + d) % d,
                                b2 * d + (j2 - sh + d) % d,
                                b3 * d + (j3 - sh + d) % d,
                                b4 * d + (j4 - sh + d) % d
                            };
                            std::sort(rot.begin(), rot.end());
                            if (rot < base) { canon = false; break; }
                        }
                        if (canon) quads.push_back({(uint8_t)b1, (uint8_t)b2, (uint8_t)b3, (uint8_t)b4, (uint8_t)j2, (uint8_t)j3, (uint8_t)j4});
                    }
                }
            }
        }
    }

    std::vector<std::vector<int>> orbit_quads(B);
    for (int qi = 0; qi < (int)quads.size(); ++qi) {
        const auto& qr = quads[qi];
        orbit_quads[qr.b1].push_back(qi);
        if (qr.b2 != qr.b1) orbit_quads[qr.b2].push_back(qi);
        if (qr.b3 != qr.b1 && qr.b3 != qr.b2) orbit_quads[qr.b3].push_back(qi);
        if (qr.b4 != qr.b1 && qr.b4 != qr.b2 && qr.b4 != qr.b3) orbit_quads[qr.b4].push_back(qi);
    }

    int N = nrows * (q * q * q * q - q) + q;
    std::atomic<bool> found(false);
    int global_best = 1000000000;
    std::vector<int> best_muls;
    std::vector<std::vector<int>> best_offs;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        RNG rng(base_seed + (uint64_t)tid * 1000003ULL + 71ULL);
        std::vector<int> muls(nrows, 1);
        std::vector<std::vector<int>> offs(nrows, std::vector<int>(B, 0));
        int nQ = (int)quads.size();
        std::vector<uint8_t> row_cov((size_t)nrows * nQ, 0), tot_cov(nQ, 0);
        std::vector<int> active; active.reserve(8192);

        auto pick_muls = [&]() -> int {
            int bm = 1000000000;
            std::vector<int> best_m(nrows, 1);
            int max_tries = (B == 1) ? 20000 : 3000;
            for (int tries = 0; tries < max_tries; ++tries) {
                muls[0] = 1;
                for (int r = 1; r < nrows; ++r) muls[r] = good_muls[rng.rand_int((uint32_t)good_muls.size())];
                int wm = check_within(muls);
                if (wm < bm) { bm = wm; best_m = muls; if (bm == 0) break; }
            }
            muls = best_m;
            return bm;
        };

        auto rebuild_cov = [&]() -> int {
            std::fill(tot_cov.begin(), tot_cov.end(), 0);
            for (int r = 0; r < nrows; ++r) {
                uint8_t* rc = &row_cov[(size_t)r * nQ];
                int m = muls[r]; const auto& orow = offs[r];
                for (int qi = 0; qi < nQ; ++qi) {
                    const auto& qr = quads[qi];
                    int p1 = orow[qr.b1];
                    int p2 = (orow[qr.b2] + (int)((long long)qr.j2 * m % d) * step) % L;
                    int p3 = (orow[qr.b3] + (int)((long long)qr.j3 * m % d) * step) % L;
                    int p4 = (orow[qr.b4] + (int)((long long)qr.j4 * m % d) * step) % L;
                    uint8_t c = ag.covers(p1, p2, p3, p4) ? 1 : 0;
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
                int cur_miss = wm;
                if (cur_miss < global_best) {
                    #pragma omp critical
                    { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                }
                if (cur_miss == 0) { found.store(true); break; }
                continue;
            }
            if (wm > 0 && global_best == 0) break;
            for (int r = 0; r < nrows; ++r) {
                offs[r][0] = 0;
                for (int b = 1; b < B; ++b) offs[r][b] = (int)rng.rand_int(L);
            }
            int cur_miss = wm * B + rebuild_cov();
            if (cur_miss < global_best) {
                #pragma omp critical
                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
            }
            int max_sweeps = (B <= 3) ? 25 : 60;
            int no_imp = 0;
            std::vector<int> vtabu((size_t)nrows * B * L, 0);
            int step_cnt = 0;
            for (int sweep = 0; sweep < max_sweeps && !found.load(std::memory_order_relaxed); ++sweep) {
                if (cur_miss == 0) {
                    bool exp = false;
                    if (found.compare_exchange_strong(exp, true)) {
                        #pragma omp critical
                        { global_best = 0; best_muls = muls; best_offs = offs; }
                    }
                    break;
                }
                if ((sweep & 3) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
                bool imp = false;
                if (no_imp == 0) {
                    int nvars = nrows * (B - 1);
                    std::vector<int> order(nvars); std::iota(order.begin(), order.end(), 0);
                    for (int i = nvars - 1; i > 0; --i) std::swap(order[i], order[rng.rand_int(i + 1)]);
                    for (int vid : order) {
                        int r = vid / (B - 1), b = 1 + (vid % (B - 1));
                        uint8_t* rc = &row_cov[(size_t)r * nQ];
                        active.clear();
                        for (int qi : orbit_quads[b]) if (tot_cov[qi] == rc[qi]) active.push_back(qi);
                        if (active.empty()) continue;
                        int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                        int cur_ua = 0; for (int qi : active) if (rc[qi] == 0) cur_ua++;
                        int best_u = 1000000000, best_cnt = 0, best_v = old_val;
                        for (int cand = 0; cand < L; ++cand) {
                            int u = 0;
                            for (int qi : active) {
                                const auto& qr = quads[qi];
                                int o1 = (qr.b1 == b) ? cand : orow[qr.b1];
                                int o2 = (qr.b2 == b) ? cand : orow[qr.b2];
                                int o3 = (qr.b3 == b) ? cand : orow[qr.b3];
                                int o4 = (qr.b4 == b) ? cand : orow[qr.b4];
                                int p2 = (o2 + (int)((long long)qr.j2 * m % d) * step) % L;
                                int p3 = (o3 + (int)((long long)qr.j3 * m % d) * step) % L;
                                int p4 = (o4 + (int)((long long)qr.j4 * m % d) * step) % L;
                                if (!ag.covers(o1, p2, p3, p4)) { u++; if (u > best_u) break; }
                            }
                            if (u < best_u) { best_u = u; best_v = cand; best_cnt = 1; }
                            else if (u == best_u && rng.rand_int(++best_cnt) == 0) best_v = cand;
                        }
                        if (best_v != old_val && best_u <= cur_ua) {
                            offs[r][b] = best_v;
                            for (int qi : orbit_quads[b]) {
                                const auto& qr = quads[qi];
                                int p1 = offs[r][qr.b1];
                                int p2 = (offs[r][qr.b2] + (int)((long long)qr.j2 * m % d) * step) % L;
                                int p3 = (offs[r][qr.b3] + (int)((long long)qr.j3 * m % d) * step) % L;
                                int p4 = (offs[r][qr.b4] + (int)((long long)qr.j4 * m % d) * step) % L;
                                uint8_t nc = ag.covers(p1, p2, p3, p4) ? 1 : 0;
                                if (nc != rc[qi]) { tot_cov[qi] = (uint8_t)(tot_cov[qi] - rc[qi] + nc); rc[qi] = nc; }
                            }
                            int delta = best_u - cur_ua;
                            cur_miss += delta;
                            if (delta < 0) imp = true;
                            if (cur_miss < global_best) {
                                #pragma omp critical
                                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                            }
                            if (cur_miss == 0) break;
                        }
                    }
                    if (!imp) no_imp = 1;
                } else {
                    std::vector<int> mlist;
                    for (int qi = 0; qi < nQ; ++qi) if (tot_cov[qi] == 0) mlist.push_back(qi);
                    if (mlist.empty()) break;
                    int pick_qi = mlist[rng.rand_int((uint32_t)mlist.size())];
                    const auto& pqr = quads[pick_qi];
                    int b_cands[4] = {pqr.b1, pqr.b2, pqr.b3, pqr.b4};
                    int best_delta = 1000000000, best_r = -1, best_b = -1, best_v = -1, best_cnt = 0;
                    for (int bi = 0; bi < 4; ++bi) {
                        int b = b_cands[bi];
                        if (b == 0) continue;
                        bool dup = false; for (int k = 0; k < bi; ++k) if (b_cands[k] == b) dup = true;
                        if (dup) continue;
                        for (int r = 0; r < nrows; ++r) {
                            uint8_t* rc = &row_cov[(size_t)r * nQ];
                            active.clear();
                            for (int qi : orbit_quads[b]) if (tot_cov[qi] == rc[qi]) active.push_back(qi);
                            int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                            int cur_ua = 0; for (int qi : active) if (rc[qi] == 0) cur_ua++;
                            for (int cand = 0; cand < L; ++cand) {
                                if (cand == old_val) continue;
                                int u = 0;
                                for (int qi : active) {
                                    const auto& qr = quads[qi];
                                    int o1 = (qr.b1 == b) ? cand : orow[qr.b1];
                                    int o2 = (qr.b2 == b) ? cand : orow[qr.b2];
                                    int o3 = (qr.b3 == b) ? cand : orow[qr.b3];
                                    int o4 = (qr.b4 == b) ? cand : orow[qr.b4];
                                    int p2 = (o2 + (int)((long long)qr.j2 * m % d) * step) % L;
                                    int p3 = (o3 + (int)((long long)qr.j3 * m % d) * step) % L;
                                    int p4 = (o4 + (int)((long long)qr.j4 * m % d) * step) % L;
                                    if (!ag.covers(o1, p2, p3, p4)) { u++; if (u - cur_ua > best_delta) break; }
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
                        for (int qi : orbit_quads[best_b]) {
                            const auto& qr = quads[qi];
                            int p1 = offs[best_r][qr.b1];
                            int p2 = (offs[best_r][qr.b2] + (int)((long long)qr.j2 * m % d) * step) % L;
                            int p3 = (offs[best_r][qr.b3] + (int)((long long)qr.j3 * m % d) * step) % L;
                            int p4 = (offs[best_r][qr.b4] + (int)((long long)qr.j4 * m % d) * step) % L;
                            uint8_t nc = ag.covers(p1, p2, p3, p4) ? 1 : 0;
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

    if (best_muls.empty()) { printf("T4_NO_MULS q=%d d=%d nrows=%d\n", q, d, nrows); return 1; }

    // Unfold best CPHF
    std::vector<std::vector<int>> cphf(nrows, std::vector<int>(k0));
    for (int r = 0; r < nrows; ++r)
        for (int b = 0; b < B; ++b)
            for (int j = 0; j < d; ++j)
                cphf[r][b * d + j] = (best_offs[r][b] + (int)((long long)j * best_muls[r] % d) * step) % L;

    // Exact scan of all C(k0, 4) quads (parallelized over c1!)
    std::vector<U4> uncov;
    #pragma omp parallel num_threads(threads)
    {
        std::vector<U4> loc;
        #pragma omp for schedule(dynamic, 1)
        for (int c1 = 0; c1 < k0; ++c1) {
            for (int c2 = c1 + 1; c2 < k0; ++c2) {
                for (int c3 = c2 + 1; c3 < k0; ++c3) {
                    std::array<uint8_t, 3> norms[10];
                    int p1s[10];
                    for (int r = 0; r < nrows; ++r) {
                        p1s[r] = cphf[r][c1];
                        norms[r] = ag.normal3(cphf[r][c1], cphf[r][c2], cphf[r][c3]);
                    }
                    for (int c4 = c3 + 1; c4 < k0; ++c4) {
                        bool ok = false;
                        for (int r = 0; r < nrows; ++r) {
                            if (ag.covers_with_normal(p1s[r], norms[r], cphf[r][c4])) { ok = true; break; }
                        }
                        if (!ok) loc.push_back({(uint16_t)c1, (uint16_t)c2, (uint16_t)c3, (uint16_t)c4});
                    }
                }
            }
        }
        #pragma omp critical
        { uncov.insert(uncov.end(), loc.begin(), loc.end()); }
    }

    // STAGE 2: Minimum hitting set column deletion
    std::vector<uint8_t> best_keep(k0, 1);
    int best_k = k0;
    if (!uncov.empty()) {
        best_k = 0;
        RNG hrng(base_seed + 999);
        int ntrials = (uncov.size() < 5000) ? 250 : 60;
        for (int trial = 0; trial < ntrials; ++trial) {
            std::vector<uint8_t> alive(k0, 1);
            std::vector<uint8_t> u_alive(uncov.size(), 1);
            int rem_u = (int)uncov.size(), kept = k0;
            while (rem_u > 0) {
                std::vector<int> deg(k0, 0);
                for (size_t i = 0; i < uncov.size(); ++i) {
                    if (!u_alive[i]) continue;
                    deg[uncov[i].a]++; deg[uncov[i].b]++; deg[uncov[i].c]++; deg[uncov[i].d]++;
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
                    if (u_alive[i] && (uncov[i].a == pick || uncov[i].b == pick || uncov[i].c == pick || uncov[i].d == pick)) {
                        u_alive[i] = 0; rem_u--;
                    }
                }
            }
            if (kept > best_k) { best_k = kept; best_keep = alive; }
        }
    }

    std::vector<std::vector<int>> kept_cphf(nrows);
    for (int r = 0; r < nrows; ++r)
        for (int c = 0; c < k0; ++c)
            if (best_keep[c]) kept_cphf[r].push_back(cphf[r][c]);
    int k_cur = (int)kept_cphf[0].size();

    // STAGE 3: Parallel greedy random column extension over all P = q^3 points (incl. origin)!
    int added_cols = 0;
    if (k_cur >= min_k_save - 10 && k_cur <= 95) {
        for (int ext_round = 0; ext_round < 25; ++ext_round) {
            std::vector<std::array<uint16_t, 3>> tris;
            for (int c1 = 0; c1 < k_cur; ++c1)
                for (int c2 = c1 + 1; c2 < k_cur; ++c2)
                    for (int c3 = c2 + 1; c3 < k_cur; ++c3)
                        tris.push_back({(uint16_t)c1, (uint16_t)c2, (uint16_t)c3});
            int ntr = (int)tris.size();
            std::vector<std::array<uint8_t, 3>> tnorm((size_t)ntr * nrows);
            for (int ti = 0; ti < ntr; ++ti) {
                int c1 = tris[ti][0], c2 = tris[ti][1], c3 = tris[ti][2];
                for (int r = 0; r < nrows; ++r)
                    tnorm[(size_t)ti * nrows + r] = ag.normal3(kept_cphf[r][c1], kept_cphf[r][c2], kept_cphf[r][c3]);
            }
            std::atomic<bool> got_col(false);
            std::vector<int> new_col(nrows);
            #pragma omp parallel num_threads(threads)
            {
                int tid = omp_get_thread_num();
                RNG erng(base_seed + ext_round * 7777ULL + tid * 99991ULL + 13ULL);
                int col[10];
                for (int tries = 0; tries < 20000 && !got_col.load(std::memory_order_relaxed); ++tries) {
                    for (int r = 0; r < nrows; ++r) col[r] = (int)erng.rand_int(P);
                    bool ok = true;
                    for (int ti = 0; ti < ntr; ++ti) {
                        bool cov = false;
                        int c1 = tris[ti][0];
                        for (int r = 0; r < nrows; ++r) {
                            if (ag.covers_with_normal(kept_cphf[r][c1], tnorm[(size_t)ti * nrows + r], col[r])) {
                                cov = true; break;
                            }
                        }
                        if (!cov) { ok = false; break; }
                    }
                    if (ok) {
                        bool exp = false;
                        if (got_col.compare_exchange_strong(exp, true)) {
                            #pragma omp critical
                            { for (int r = 0; r < nrows; ++r) new_col[r] = col[r]; }
                        }
                        break;
                    }
                }
            }
            if (!got_col.load()) break;
            for (int r = 0; r < nrows; ++r) kept_cphf[r].push_back(new_col[r]);
            k_cur++; added_cols++;
        }
    }

    double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("T4_AFF q=%d d=%d B=%d nrows=%d N=%d | s1_miss=%d uncov=%zu kept=%d (+ext=%d -> k=%d) min_save=%d [%.2fs]\n",
           q, d, B, nrows, N, global_best, uncov.size(), k_cur - added_cols, added_cols, k_cur, min_k_save, dt_tot);
    fflush(stdout);

    if (k_cur < min_k_save) return 1;

    // Exact C(k_cur, 4) verification
    std::atomic<bool> bad(false);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int c1 = 0; c1 < k_cur; ++c1) {
        if (bad.load(std::memory_order_relaxed)) continue;
        for (int c2 = c1 + 1; c2 < k_cur; ++c2)
            for (int c3 = c2 + 1; c3 < k_cur; ++c3) {
                std::array<uint8_t, 3> norms[10]; int p1s[10];
                for (int r = 0; r < nrows; ++r) { p1s[r] = kept_cphf[r][c1]; norms[r] = ag.normal3(kept_cphf[r][c1], kept_cphf[r][c2], kept_cphf[r][c3]); }
                for (int c4 = c3 + 1; c4 < k_cur; ++c4) {
                    bool ok = false;
                    for (int r = 0; r < nrows; ++r) if (ag.covers_with_normal(p1s[r], norms[r], kept_cphf[r][c4])) { ok = true; break; }
                    if (!ok) { bad.store(true); break; }
                }
            }
    }
    if (bad.load()) { fprintf(stderr, "T4 VERIFY FAIL!\n"); return 2; }

    std::string out_path = out_dir + "/t4_k" + std::to_string(k_cur) + "_v" + std::to_string(q) + "__N" + std::to_string(N) + ".txt";
    std::ofstream f(out_path);
    for (int x0 = 0; x0 < q; ++x0) {
        for (int c = 0; c < k_cur; ++c) { if (c) f << ' '; f << x0; }
        f << '\n';
    }
    for (int r = 0; r < nrows; ++r)
        for (int x1 = 0; x1 < q; ++x1)
            for (int x2 = 0; x2 < q; ++x2)
                for (int x3 = 0; x3 < q; ++x3) {
                    if (x1 == 0 && x2 == 0 && x3 == 0) continue;
                    for (int x0 = 0; x0 < q; ++x0) {
                        for (int c = 0; c < k_cur; ++c) {
                            const auto& pt = ag.pts[kept_cphf[r][c]];
                            int s1 = ag.gf.add[ag.gf.mul[pt[0]][x1]][ag.gf.mul[pt[1]][x2]];
                            int s2 = ag.gf.add[s1][ag.gf.mul[pt[2]][x3]];
                            int val = ag.gf.add[x0][s2];
                            if (c) f << ' '; f << val;
                        }
                        f << '\n';
                    }
                }
    printf("  SAVED_VALID %s (%d x %d)\n", out_path.c_str(), N, k_cur);
    fflush(stdout);
    return 0;
}
