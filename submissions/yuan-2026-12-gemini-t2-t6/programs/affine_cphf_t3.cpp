// affine_cphf_t3.cpp:
//   Partly-cyclic AFFINE CPHF(n; k, q, 3) over AG(2, q) yielding CA(n*(q^3 - q) + q; 3, k, q)!
//   Uses cyclic subgroup of GF(q^2)* of order d | (q^2 - 1) acting on AG(2,q)\{0}:
//   Stage 1: 16-thread fast-restart coordinate-descent over B cyclic orbits of length d.
//   Stage 2: Minimum-hitting-set column deletion (300 randomized greedy trials) -> 0 uncovered triples.
//   Stage 3: Parallel greedy random column extension over all q^2 points of AG(2,q) (incl. origin).
//   Stage 4: Exact C(k,3) verification + CA(n*(q^3-q)+q; 3, k, q) output.
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 affine_cphf_t3.cpp -o affine_cphf_t3
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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
    std::vector<std::vector<int>> add, sub, mul;
    std::vector<int> inv;
    void init(int q_) {
        q = q_;
        add.assign(q, std::vector<int>(q, 0));
        sub.assign(q, std::vector<int>(q, 0));
        mul.assign(q, std::vector<int>(q, 0));
        inv.assign(q, 0);
        if (q == 3 || q == 5 || q == 7 || q == 11 || q == 13 || q == 17 || q == 19) {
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
            else if (q == 16) { p = 2; m = 4; poly = {1, 1, 0, 0, 1}; }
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

struct AG2 {
    GF gf;
    int q, L, P; // L = q^2 - 1 nonzero points, P = q^2 total points (pts[L] = origin {1,0,0})
    std::vector<std::array<int, 3>> pts;
    std::vector<uint16_t> line_of; // P * P
    void init(int q_) {
        q = q_; gf.init(q); L = q * q - 1; P = q * q;
        bool ok = false; int bc0 = 0, bc1 = 0;
        for (int c0 = 1; c0 < q && !ok; ++c0)
            for (int c1 = 0; c1 < q && !ok; ++c1) {
                int v0 = 1, v1 = 0; bool good = true;
                for (int step = 1; step <= L; ++step) {
                    int nv0 = gf.sub[0][gf.mul[c0][v1]];
                    int nv1 = gf.sub[v0][gf.mul[c1][v1]];
                    v0 = nv0; v1 = nv1;
                    if (step < L && v0 == 1 && v1 == 0) { good = false; break; }
                }
                if (good && v0 == 1 && v1 == 0) { bc0 = c0; bc1 = c1; ok = true; }
            }
        assert(ok);
        pts.resize(P);
        int v0 = 1, v1 = 0;
        for (int i = 0; i < L; ++i) {
            pts[i] = {1, v0, v1};
            int nv0 = gf.sub[0][gf.mul[bc0][v1]];
            int nv1 = gf.sub[v0][gf.mul[bc1][v1]];
            v0 = nv0; v1 = nv1;
        }
        pts[L] = {1, 0, 0};

        line_of.assign(P * P, 0xFFFF);
        std::vector<int> lmap(q * q * q, -1); int nlines = 0;
        for (int a = 0; a < P; ++a)
            for (int b = a + 1; b < P; ++b) {
                const auto& A = pts[a]; const auto& B = pts[b];
                int w0 = gf.sub[gf.mul[A[1]][B[2]]][gf.mul[A[2]][B[1]]];
                int w1 = gf.sub[gf.mul[A[2]][B[0]]][gf.mul[A[0]][B[2]]];
                int w2 = gf.sub[gf.mul[A[0]][B[1]]][gf.mul[A[1]][B[0]]];
                int lead = w0 ? w0 : (w1 ? w1 : w2);
                int il = gf.inv[lead];
                w0 = gf.mul[w0][il]; w1 = gf.mul[w1][il]; w2 = gf.mul[w2][il];
                int key = (w0 * q + w1) * q + w2;
                if (lmap[key] == -1) lmap[key] = nlines++;
                uint16_t lid = (uint16_t)lmap[key];
                line_of[a * P + b] = lid; line_of[b * P + a] = lid;
            }
        assert(nlines == q * q + q);
    }
    inline bool covers(int a, int b, int c) const {
        if (a == b || a == c || b == c) return false;
        return line_of[a * P + b] != line_of[a * P + c];
    }
};

struct Triple { uint8_t b1, b2, b3, j2, j3; };
struct U3 { uint16_t a, b, c; };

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

    AG2 ag; ag.init(q);
    int L = ag.L, P = ag.P; assert(L % d == 0);
    int step = L / d, k0 = B * d;

    std::vector<int> good_muls;
    for (int m = 1; m < d; ++m) if (std::gcd(m, d) == 1) good_muls.push_back(m);

    std::vector<std::pair<int, int>> within_triples;
    for (int j2 = 1; j2 < d; ++j2)
        for (int j3 = j2 + 1; j3 < d; ++j3) {
            int g1 = j2, g2 = j3 - j2, g3 = d - j3;
            if ((g1 < g2 || (g1 == g2 && g2 <= g3)) && g1 <= g3) within_triples.push_back({j2, j3});
        }

    auto check_within = [&](const std::vector<int>& muls) -> int {
        int miss = 0;
        for (auto [j2, j3] : within_triples) {
            bool ok = false;
            for (int r = 0; r < nrows; ++r) {
                int p2 = (int)(((long long)j2 * muls[r] % d) * step);
                int p3 = (int)(((long long)j3 * muls[r] % d) * step);
                if (ag.covers(0, p2, p3)) { ok = true; break; }
            }
            if (!ok) miss++;
        }
        return miss;
    };

    std::vector<Triple> triples;
    for (int b1 = 0; b1 < B; ++b1)
        for (int b2 = 0; b2 < B; ++b2) {
            if (b1 == b2) continue;
            for (int j2 = 1; j2 <= d / 2; ++j2)
                for (int j3 = 0; j3 < d; ++j3)
                    triples.push_back({(uint8_t)b1, (uint8_t)b1, (uint8_t)b2, (uint8_t)j2, (uint8_t)j3});
        }
    for (int b1 = 0; b1 < B; ++b1)
        for (int b2 = b1 + 1; b2 < B; ++b2)
            for (int b3 = b2 + 1; b3 < B; ++b3)
                for (int j2 = 0; j2 < d; ++j2)
                    for (int j3 = 0; j3 < d; ++j3)
                        triples.push_back({(uint8_t)b1, (uint8_t)b2, (uint8_t)b3, (uint8_t)j2, (uint8_t)j3});

    std::vector<std::vector<int>> orbit_triples(B);
    for (int ti = 0; ti < (int)triples.size(); ++ti) {
        const auto& tr = triples[ti];
        orbit_triples[tr.b1].push_back(ti);
        if (tr.b2 != tr.b1) orbit_triples[tr.b2].push_back(ti);
        if (tr.b3 != tr.b1 && tr.b3 != tr.b2) orbit_triples[tr.b3].push_back(ti);
    }

    int N = nrows * (q * q * q - q) + q;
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
        int nT = (int)triples.size();
        std::vector<uint8_t> row_cov((size_t)nrows * nT, 0), tot_cov(nT, 0);
        std::vector<int> active; active.reserve(8192);

        auto pick_valid_muls = [&]() -> bool {
            for (int tries = 0; tries < 50000; ++tries) {
                muls[0] = 1;
                for (int r = 1; r < nrows; ++r) muls[r] = good_muls[rng.rand_int((uint32_t)good_muls.size())];
                if (check_within(muls) == 0) return true;
            }
            return false;
        };

        auto rebuild_cov = [&]() -> int {
            std::fill(tot_cov.begin(), tot_cov.end(), 0);
            for (int r = 0; r < nrows; ++r) {
                uint8_t* rc = &row_cov[(size_t)r * nT];
                int m = muls[r]; const auto& orow = offs[r];
                for (int ti = 0; ti < nT; ++ti) {
                    const auto& tr = triples[ti];
                    int p1 = orow[tr.b1];
                    int p2 = (orow[tr.b2] + (int)((long long)tr.j2 * m % d) * step) % L;
                    int p3 = (orow[tr.b3] + (int)((long long)tr.j3 * m % d) * step) % L;
                    uint8_t c = ag.covers(p1, p2, p3) ? 1 : 0;
                    rc[ti] = c; tot_cov[ti] += c;
                }
            }
            int miss = 0;
            for (int ti = 0; ti < nT; ++ti) if (tot_cov[ti] == 0) miss++;
            return miss;
        };

        while (!found.load(std::memory_order_relaxed)) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= t1_sec) break;
            if (!pick_valid_muls()) break;
            for (int r = 0; r < nrows; ++r) {
                offs[r][0] = 0;
                for (int b = 1; b < B; ++b) offs[r][b] = (int)rng.rand_int(L);
            }
            int cur_miss = rebuild_cov();
            if (cur_miss < global_best) {
                #pragma omp critical
                { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
            }
            int max_sweeps = (B <= 5) ? 20 : 80;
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
                    // Fast greedy coordinate sweep
                    int nvars = nrows * (B - 1);
                    std::vector<int> order(nvars); std::iota(order.begin(), order.end(), 0);
                    for (int i = nvars - 1; i > 0; --i) std::swap(order[i], order[rng.rand_int(i + 1)]);
                    for (int vid : order) {
                        int r = vid / (B - 1), b = 1 + (vid % (B - 1));
                        uint8_t* rc = &row_cov[(size_t)r * nT];
                        active.clear();
                        for (int ti : orbit_triples[b]) if (tot_cov[ti] == rc[ti]) active.push_back(ti);
                        if (active.empty()) continue;
                        int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                        int cur_ua = 0; for (int ti : active) if (rc[ti] == 0) cur_ua++;
                        int best_u = 1000000000, best_cnt = 0, best_v = old_val;
                        for (int cand = 0; cand < L; ++cand) {
                            int u = 0;
                            for (int ti : active) {
                                const auto& tr = triples[ti];
                                int o1 = (tr.b1 == b) ? cand : orow[tr.b1];
                                int o2 = (tr.b2 == b) ? cand : orow[tr.b2];
                                int o3 = (tr.b3 == b) ? cand : orow[tr.b3];
                                int p2 = (o2 + (int)((long long)tr.j2 * m % d) * step) % L;
                                int p3 = (o3 + (int)((long long)tr.j3 * m % d) * step) % L;
                                if (!ag.covers(o1, p2, p3)) { u++; if (u > best_u) break; }
                            }
                            if (u < best_u) { best_u = u; best_v = cand; best_cnt = 1; }
                            else if (u == best_u && rng.rand_int(++best_cnt) == 0) best_v = cand;
                        }
                        if (best_v != old_val && best_u <= cur_ua) {
                            offs[r][b] = best_v;
                            for (int ti : orbit_triples[b]) {
                                const auto& tr = triples[ti];
                                int p1 = offs[r][tr.b1];
                                int p2 = (offs[r][tr.b2] + (int)((long long)tr.j2 * m % d) * step) % L;
                                int p3 = (offs[r][tr.b3] + (int)((long long)tr.j3 * m % d) * step) % L;
                                uint8_t nc = ag.covers(p1, p2, p3) ? 1 : 0;
                                if (nc != rc[ti]) { tot_cov[ti] = (uint8_t)(tot_cov[ti] - rc[ti] + nc); rc[ti] = nc; }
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
                    // Missing-triple-guided TABU step to escape local minima!
                    std::vector<int> mlist;
                    for (int ti = 0; ti < nT; ++ti) if (tot_cov[ti] == 0) mlist.push_back(ti);
                    if (mlist.empty()) { cur_miss = 0; break; }
                    int pick_ti = mlist[rng.rand_int((uint32_t)mlist.size())];
                    const auto& ptr = triples[pick_ti];
                    int b_cands[3] = {ptr.b1, ptr.b2, ptr.b3};
                    int best_delta = 1000000000, best_r = -1, best_b = -1, best_v = -1, best_cnt = 0;
                    for (int bi = 0; bi < 3; ++bi) {
                        int b = b_cands[bi];
                        if (b == 0) continue;
                        if (bi > 0 && b == b_cands[bi - 1]) continue;
                        if (bi == 2 && b == b_cands[0]) continue;
                        for (int r = 0; r < nrows; ++r) {
                            uint8_t* rc = &row_cov[(size_t)r * nT];
                            active.clear();
                            for (int ti : orbit_triples[b]) if (tot_cov[ti] == rc[ti]) active.push_back(ti);
                            int m = muls[r]; const auto& orow = offs[r]; int old_val = orow[b];
                            int cur_ua = 0; for (int ti : active) if (rc[ti] == 0) cur_ua++;
                            for (int cand = 0; cand < L; ++cand) {
                                if (cand == old_val) continue;
                                int u = 0;
                                for (int ti : active) {
                                    const auto& tr = triples[ti];
                                    int o1 = (tr.b1 == b) ? cand : orow[tr.b1];
                                    int o2 = (tr.b2 == b) ? cand : orow[tr.b2];
                                    int o3 = (tr.b3 == b) ? cand : orow[tr.b3];
                                    int p2 = (o2 + (int)((long long)tr.j2 * m % d) * step) % L;
                                    int p3 = (o3 + (int)((long long)tr.j3 * m % d) * step) % L;
                                    if (!ag.covers(o1, p2, p3)) { u++; if (u - cur_ua > best_delta) break; }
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
                        uint8_t* rc = &row_cov[(size_t)best_r * nT];
                        int m = muls[best_r];
                        for (int ti : orbit_triples[best_b]) {
                            const auto& tr = triples[ti];
                            int p1 = offs[best_r][tr.b1];
                            int p2 = (offs[best_r][tr.b2] + (int)((long long)tr.j2 * m % d) * step) % L;
                            int p3 = (offs[best_r][tr.b3] + (int)((long long)tr.j3 * m % d) * step) % L;
                            uint8_t nc = ag.covers(p1, p2, p3) ? 1 : 0;
                            if (nc != rc[ti]) { tot_cov[ti] = (uint8_t)(tot_cov[ti] - rc[ti] + nc); rc[ti] = nc; }
                        }
                        cur_miss += best_delta;
                        if (cur_miss < global_best) {
                            #pragma omp critical
                            { if (cur_miss < global_best) { global_best = cur_miss; best_muls = muls; best_offs = offs; } }
                            no_imp = 1;
                        } else {
                            no_imp++;
                        }
                        if (no_imp > 35) break;
                    } else {
                        break;
                    }
                }
            }
        }
    }

    if (best_muls.empty()) { printf("NO_VALID_MULS q=%d d=%d nrows=%d\n", q, d, nrows); return 1; }

    // Unfold best CPHF
    std::vector<std::vector<int>> cphf(nrows, std::vector<int>(k0));
    for (int r = 0; r < nrows; ++r)
        for (int b = 0; b < B; ++b)
            for (int j = 0; j < d; ++j)
                cphf[r][b * d + j] = (best_offs[r][b] + (int)((long long)j * best_muls[r] % d) * step) % L;

    // Find all uncovered triples
    std::vector<U3> uncov;
    for (int c1 = 0; c1 < k0; ++c1)
        for (int c2 = c1 + 1; c2 < k0; ++c2) {
            int p1[8], p2[8]; uint16_t ln[8]; bool eq[8];
            for (int r = 0; r < nrows; ++r) {
                p1[r] = cphf[r][c1]; p2[r] = cphf[r][c2];
                eq[r] = (p1[r] == p2[r]);
                ln[r] = eq[r] ? 0xFFFF : ag.line_of[p1[r] * P + p2[r]];
            }
            for (int c3 = c2 + 1; c3 < k0; ++c3) {
                bool ok = false;
                for (int r = 0; r < nrows; ++r) {
                    if (eq[r]) continue;
                    int p3 = cphf[r][c3];
                    if (p3 != p1[r] && p3 != p2[r] && ag.line_of[p1[r] * P + p3] != ln[r]) { ok = true; break; }
                }
                if (!ok) uncov.push_back({(uint16_t)c1, (uint16_t)c2, (uint16_t)c3});
            }
        }

    // STAGE 2: Minimum hitting set column deletion
    std::vector<uint8_t> best_keep(k0, 1);
    int best_k = k0;
    if (!uncov.empty()) {
        best_k = 0;
        RNG hrng(base_seed + 999);
        for (int trial = 0; trial < 300; ++trial) {
            std::vector<uint8_t> alive(k0, 1);
            std::vector<uint8_t> u_alive(uncov.size(), 1);
            int rem_u = (int)uncov.size(), kept = k0;
            while (rem_u > 0) {
                std::vector<int> deg(k0, 0);
                for (size_t i = 0; i < uncov.size(); ++i) {
                    if (!u_alive[i]) continue;
                    deg[uncov[i].a]++; deg[uncov[i].b]++; deg[uncov[i].c]++;
                }
                int max_d = 0, pick = -1, cnt = 0;
                for (int c = 0; c < k0; ++c) {
                    if (!alive[c] || deg[c] == 0) continue;
                    if (deg[c] > max_d) { max_d = deg[c]; pick = c; cnt = 1; }
                    else if (deg[c] == max_d && hrng.rand_int(++cnt) == 0) pick = c;
                }
                alive[pick] = 0; kept--;
                for (size_t i = 0; i < uncov.size(); ++i) {
                    if (u_alive[i] && (uncov[i].a == pick || uncov[i].b == pick || uncov[i].c == pick)) {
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

    // STAGE 3: Parallel greedy random column extension over all P = q^2 affine points (incl. origin)!
    int added_cols = 0;
    if (k_cur >= min_k_save - 25) {
        for (int ext_round = 0; ext_round < 60; ++ext_round) {
            std::vector<std::pair<int, int>> pairs;
            pairs.reserve((size_t)k_cur * (k_cur - 1) / 2);
            for (int c1 = 0; c1 < k_cur; ++c1)
                for (int c2 = c1 + 1; c2 < k_cur; ++c2) pairs.push_back({c1, c2});
            int np = (int)pairs.size();
            std::vector<uint16_t> pln((size_t)np * nrows);
            std::vector<uint8_t> peq((size_t)np * nrows);
            for (int pi = 0; pi < np; ++pi) {
                int c1 = pairs[pi].first, c2 = pairs[pi].second;
                for (int r = 0; r < nrows; ++r) {
                    int a = kept_cphf[r][c1], b = kept_cphf[r][c2];
                    peq[(size_t)pi * nrows + r] = (a == b) ? 1 : 0;
                    pln[(size_t)pi * nrows + r] = (a == b) ? 0xFFFF : ag.line_of[a * P + b];
                }
            }
            std::atomic<bool> got_col(false);
            std::vector<int> new_col(nrows);
            #pragma omp parallel num_threads(threads)
            {
                int tid = omp_get_thread_num();
                RNG erng(base_seed + ext_round * 7777ULL + tid * 99991ULL + 13ULL);
                int col[8];
                for (int tries = 0; tries < 40000 && !got_col.load(std::memory_order_relaxed); ++tries) {
                    for (int r = 0; r < nrows; ++r) col[r] = (int)erng.rand_int(P);
                    bool ok = true;
                    for (int pi = 0; pi < np; ++pi) {
                        bool cov = false;
                        int c1 = pairs[pi].first, c2 = pairs[pi].second;
                        for (int r = 0; r < nrows; ++r) {
                            if (peq[(size_t)pi * nrows + r]) continue;
                            int p3 = col[r];
                            int a = kept_cphf[r][c1], b = kept_cphf[r][c2];
                            if (p3 != a && p3 != b && ag.line_of[a * P + p3] != pln[(size_t)pi * nrows + r]) {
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
    printf("AFF_RES q=%d d=%d B=%d nrows=%d N=%d | s1_orb_miss=%d uncov=%zu kept=%d (+ext=%d -> k=%d) min_save=%d [%.2fs]\n",
           q, d, B, nrows, N, global_best, uncov.size(), k_cur - added_cols, added_cols, k_cur, min_k_save, dt_tot);
    fflush(stdout);

    if (k_cur < min_k_save) return 1;

    // Exact full C(k,3) verification
    for (int c1 = 0; c1 < k_cur; ++c1)
        for (int c2 = c1 + 1; c2 < k_cur; ++c2)
            for (int c3 = c2 + 1; c3 < k_cur; ++c3) {
                bool cov = false;
                for (int r = 0; r < nrows; ++r)
                    if (ag.covers(kept_cphf[r][c1], kept_cphf[r][c2], kept_cphf[r][c3])) { cov = true; break; }
                if (!cov) { fprintf(stderr, "VERIFY FAIL (%d,%d,%d)!\n", c1, c2, c3); return 2; }
            }

    std::string out_path = out_dir + "/t3_k" + std::to_string(k_cur) + "_v" + std::to_string(q) + "__N" + std::to_string(N) + ".txt";
    std::ofstream f(out_path);
    // q shared constant rows (y=0, z=0, x=0..q-1)
    for (int x = 0; x < q; ++x) {
        for (int c = 0; c < k_cur; ++c) { if (c) f << ' '; f << x; }
        f << '\n';
    }
    // nrows * (q^3 - q) non-constant rows: val = x + b*y + c*z
    for (int r = 0; r < nrows; ++r)
        for (int y = 0; y < q; ++y)
            for (int z = 0; z < q; ++z) {
                if (y == 0 && z == 0) continue;
                for (int x = 0; x < q; ++x) {
                    for (int c = 0; c < k_cur; ++c) {
                        const auto& pt = ag.pts[kept_cphf[r][c]];
                        int by = ag.gf.mul[pt[1]][y];
                        int cz = ag.gf.mul[pt[2]][z];
                        int val = ag.gf.add[x][ag.gf.add[by][cz]];
                        if (c) f << ' '; f << val;
                    }
                    f << '\n';
                }
            }
    printf("  SAVED_VALID %s (%d x %d)\n", out_path.c_str(), N, k_cur);
    fflush(stdout);
    return 0;
}
