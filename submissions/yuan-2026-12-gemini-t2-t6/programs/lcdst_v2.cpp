// lcdst_v2.cpp: Ultra-fast Missing-Tuple-Guided Tabu + Focused SA for LCDST Cyclic Cover Starters
// (Z_k x Z_{v-s}, s fixed symbols, optional add_const=1 for g constant rows).
// Also supports outputting near-zero-miss starters unfolded with extra rows for full-array repair!
// Compile: g++ -O3 -march=native -fopenmp lcdst_v2.cpp -o lcdst_v2
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <string>
#include <vector>

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
        s = x;
        return x * 0x2545F4914F6CDD1DULL;
    }
    inline uint32_t rand_int(uint32_t n) { return (uint32_t)(next() % n); }
    inline double rand_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

bool solve_residual_fixed(int s, int k, int N_s,
                          const std::vector<uint8_t>& need,
                          std::vector<uint8_t>& out_rows,
                          long long max_iters, double time_limit_sec, int num_threads, uint64_t seed) {
    int num_pairs = k * (k - 1) / 2;
    int total_needed = 0;
    for (uint8_t x : need) total_needed += x;
    if (total_needed == 0) { out_rows.clear(); return true; }
    if (N_s <= 0) return false;
    if (s == 1) { out_rows.assign(k, 0); return (N_s >= 1); }

    std::atomic<bool> found(false);
    auto t_start = std::chrono::steady_clock::now();
    int s2 = s * s;

    std::vector<int> pair_idx(k * k, -1);
    int pid = 0;
    for (int c1 = 0; c1 < k; ++c1)
        for (int c2 = c1 + 1; c2 < k; ++c2)
            pair_idx[c1 * k + c2] = pid++;

    #pragma omp parallel num_threads(num_threads)
    {
        int tid = omp_get_thread_num();
        RNG rng(seed + (uint64_t)tid * 999983ULL + 7ULL);
        double p_rw = 0.01 + 0.008 * (tid % 6);
        int tenure_base = 4 + (tid % 4) * 3;

        std::vector<uint8_t> B(N_s * k);
        for (int i = 0; i < N_s * k; ++i) B[i] = (uint8_t)rng.rand_int(s);

        std::vector<uint16_t> cnt((size_t)k * k * s2, 0);
        std::vector<uint8_t> req((size_t)k * k * s2, 0);
        for (int c1 = 0; c1 < k; ++c1) {
            for (int c2 = c1 + 1; c2 < k; ++c2) {
                int p = pair_idx[c1 * k + c2];
                for (int a = 0; a < s; ++a) {
                    for (int b = 0; b < s; ++b) {
                        uint8_t nd = need[(size_t)p * s2 + a * s + b];
                        req[(size_t)c1 * k * s2 + c2 * s2 + a * s + b] = nd;
                        req[(size_t)c2 * k * s2 + c1 * s2 + b * s + a] = nd;
                    }
                }
            }
        }
        for (int r = 0; r < N_s; ++r)
            for (int c1 = 0; c1 < k; ++c1) {
                uint8_t a = B[r * k + c1];
                for (int c2 = 0; c2 < k; ++c2)
                    if (c1 != c2) cnt[(size_t)c1 * k * s2 + c2 * s2 + a * s + B[r * k + c2]]++;
            }

        std::vector<int> miss_pos((size_t)num_pairs * s2, -1);
        std::vector<uint32_t> miss_list;
        for (int c1 = 0; c1 < k; ++c1) {
            for (int c2 = c1 + 1; c2 < k; ++c2) {
                int p = pair_idx[c1 * k + c2];
                for (int ab = 0; ab < s2; ++ab) {
                    if (need[(size_t)p * s2 + ab] && cnt[(size_t)c1 * k * s2 + c2 * s2 + ab] == 0) {
                        miss_pos[(size_t)p * s2 + ab] = (int)miss_list.size();
                        miss_list.push_back(((uint32_t)c1 << 18) | ((uint32_t)c2 << 8) | (uint32_t)ab);
                    }
                }
            }
        }
        int n_miss = (int)miss_list.size();
        int local_best = n_miss;
        std::vector<uint32_t> tabu((size_t)N_s * k * s, 0);

        auto add_m = [&](int c1, int c2, int ab) {
            int p = pair_idx[c1 * k + c2];
            miss_pos[(size_t)p * s2 + ab] = (int)miss_list.size();
            miss_list.push_back(((uint32_t)c1 << 18) | ((uint32_t)c2 << 8) | (uint32_t)ab);
        };
        auto rem_m = [&](int c1, int c2, int ab) {
            int p = pair_idx[c1 * k + c2];
            int idx = miss_pos[(size_t)p * s2 + ab];
            uint32_t last = miss_list.back();
            miss_list[idx] = last;
            int lc1 = (int)(last >> 18);
            int lc2 = (int)((last >> 8) & 1023);
            int lab = (int)(last & 255);
            miss_pos[(size_t)pair_idx[lc1 * k + lc2] * s2 + lab] = idx;
            miss_list.pop_back();
            miss_pos[(size_t)p * s2 + ab] = -1;
        };

        auto eval_m = [&](int r, int c, uint8_t nv) -> int {
            uint8_t ov = B[r * k + c];
            if (nv == ov) return 1000000;
            int delta = 0;
            const uint8_t* row = &B[r * k];
            const uint16_t* cc = &cnt[(size_t)c * k * s2];
            const uint8_t* rq = &req[(size_t)c * k * s2];
            for (int c2 = 0; c2 < k; ++c2) {
                if (c2 == c) continue;
                uint8_t b = row[c2];
                int oab = ov * s + b, nab = nv * s + b;
                if (rq[c2 * s2 + oab] && cc[c2 * s2 + oab] == 1) delta++;
                if (rq[c2 * s2 + nab] && cc[c2 * s2 + nab] == 0) delta--;
            }
            return delta;
        };

        auto apply_m = [&](int r, int c, uint8_t nv, uint32_t iter) {
            uint8_t ov = B[r * k + c];
            B[r * k + c] = nv;
            tabu[((size_t)r * k + c) * s + ov] = iter + (uint32_t)(tenure_base + rng.rand_int(10));
            const uint8_t* row = &B[r * k];
            uint16_t* cc = &cnt[(size_t)c * k * s2];
            const uint8_t* rq = &req[(size_t)c * k * s2];
            for (int c2 = 0; c2 < k; ++c2) {
                if (c2 == c) continue;
                uint8_t b = row[c2];
                int oab = ov * s + b, nab = nv * s + b;
                int roab = b * s + ov, rnab = b * s + nv;
                cc[c2 * s2 + oab]--;
                cnt[(size_t)c2 * k * s2 + c * s2 + roab]--;
                if (rq[c2 * s2 + oab] && cc[c2 * s2 + oab] == 0) {
                    if (c < c2) add_m(c, c2, oab); else add_m(c2, c, roab);
                }
                if (rq[c2 * s2 + nab] && cc[c2 * s2 + nab] == 0) {
                    if (c < c2) rem_m(c, c2, nab); else rem_m(c2, c, rnab);
                }
                cc[c2 * s2 + nab]++;
                cnt[(size_t)c2 * k * s2 + c * s2 + rnab]++;
            }
            n_miss = (int)miss_list.size();
        };

        for (long long iter = 0; iter < max_iters; ++iter) {
            if (n_miss == 0) {
                bool exp = false;
                if (found.compare_exchange_strong(exp, true)) {
                    #pragma omp critical
                    { out_rows = B; }
                }
                break;
            }
            if ((iter & 4095) == 0) {
                if (found.load(std::memory_order_relaxed)) break;
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() >= time_limit_sec) break;
            }
            uint32_t mc = miss_list[rng.rand_int((uint32_t)n_miss)];
            int c1 = (int)(mc >> 18), c2 = (int)((mc >> 8) & 1023), ab = (int)(mc & 255);
            uint8_t a = (uint8_t)(ab / s), b = (uint8_t)(ab % s);
            uint32_t uiter = (uint32_t)iter;

            if (rng.rand_double() < p_rw) {
                int r = rng.rand_int(N_s);
                if (rng.rand_int(2) == 0) { if (B[r * k + c1] != a) apply_m(r, c1, a, uiter); }
                else { if (B[r * k + c2] != b) apply_m(r, c2, b, uiter); }
                continue;
            }

            int best_d = 1000000, best_cnt = 0, br = 0, bc = c1; uint8_t bv = a;
            int all_d = 1000000, all_cnt = 0, ar = 0, ac = c1; uint8_t av = a;
            for (int r = 0; r < N_s; ++r) {
                if (B[r * k + c2] == b && B[r * k + c1] != a) {
                    int d = eval_m(r, c1, a);
                    if (d < all_d) { all_d = d; ar = r; ac = c1; av = a; all_cnt = 1; }
                    else if (d == all_d && rng.rand_int(++all_cnt) == 0) { ar = r; ac = c1; av = a; }
                    if (tabu[((size_t)r * k + c1) * s + a] <= uiter || n_miss + d < local_best) {
                        if (d < best_d) { best_d = d; br = r; bc = c1; bv = a; best_cnt = 1; }
                        else if (d == best_d && rng.rand_int(++best_cnt) == 0) { br = r; bc = c1; bv = a; }
                    }
                }
                if (B[r * k + c1] == a && B[r * k + c2] != b) {
                    int d = eval_m(r, c2, b);
                    if (d < all_d) { all_d = d; ar = r; ac = c2; av = b; all_cnt = 1; }
                    else if (d == all_d && rng.rand_int(++all_cnt) == 0) { ar = r; ac = c2; av = b; }
                    if (tabu[((size_t)r * k + c2) * s + b] <= uiter || n_miss + d < local_best) {
                        if (d < best_d) { best_d = d; br = r; bc = c2; bv = b; best_cnt = 1; }
                        else if (d == best_d && rng.rand_int(++best_cnt) == 0) { br = r; bc = c2; bv = b; }
                    }
                }
            }
            if (best_cnt > 0) apply_m(br, bc, bv, uiter);
            else if (all_cnt > 0) apply_m(ar, ac, av, uiter);
            else {
                int r = rng.rand_int(N_s);
                if (rng.rand_int(2) == 0) apply_m(r, c1, a, uiter);
                else apply_m(r, c2, b, uiter);
            }
            if (n_miss < local_best) local_best = n_miss;
        }
    }
    return found.load();
}

bool verify_t2(const std::vector<uint8_t>& arr, int N, int k, int v) {
    int v2 = v * v;
    std::vector<uint8_t> seen(v2);
    for (int c1 = 0; c1 < k; ++c1) {
        for (int c2 = c1 + 1; c2 < k; ++c2) {
            std::fill(seen.begin(), seen.end(), 0);
            int cnt = 0;
            for (int r = 0; r < N; ++r) {
                int idx = arr[r * k + c1] * v + arr[r * k + c2];
                if (!seen[idx]) { seen[idx] = 1; cnt++; }
            }
            if (cnt != v2) return false;
        }
    }
    return true;
}

void write_ca(const std::string& path, const std::vector<uint8_t>& arr, int N, int k) {
    std::ofstream f(path);
    for (int r = 0; r < N; ++r) {
        for (int c = 0; c < k; ++c) {
            if (c) f << ' ';
            f << (int)arr[r * k + c];
        }
        f << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <v> <k> <s> <time_sec> <threads> [out_ca.txt] [add_const=0] [seed]\n", argv[0]);
        return 1;
    }
    int v = atoi(argv[1]);
    int k = atoi(argv[2]);
    int s = atoi(argv[3]);
    double time_sec = atof(argv[4]);
    int threads = atoi(argv[5]);
    std::string out_path = (argc >= 7) ? argv[6] : "";
    int add_const = (argc >= 8) ? atoi(argv[7]) : 0;
    uint64_t base_seed = (argc >= 9) ? strtoull(argv[8], nullptr, 10) : 987654321ULL;

    int g = v - s;
    int D = k / 2;
    int C = g + 2 * s;
    int start_cd = add_const ? 1 : 0;

    int8_t CODE[32][32];
    for (int a = 0; a < v; ++a) {
        for (int b = 0; b < v; ++b) {
            if (a < g && b < g) {
                int d = (b - a + g) % g;
                CODE[a][b] = (add_const && d == 0) ? -1 : (int8_t)d;
            } else if (a < g && b >= g) {
                CODE[a][b] = (int8_t)(g + (b - g));
            } else if (a >= g && b < g) {
                CODE[a][b] = (int8_t)(g + s + (a - g));
            } else {
                CODE[a][b] = -1;
            }
        }
    }

    std::atomic<bool> found(false);
    std::atomic<int> global_best(1000000000);
    std::vector<uint8_t> best_vec;
    long long found_iters = 0;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        RNG rng(base_seed + (uint64_t)tid * 1000003ULL + 43ULL);

        // 3 search flavors across 16 threads:
        // flavor 0 (8 threads): Missing-Tuple-Guided Tabu! (picks a random missing (d, cd), evaluates all fixing moves)
        // flavor 1 (4 threads): Missing-Tuple-Guided SA!
        // flavor 2 (4 threads): Full-neighborhood steepest Tabu with perturbation kicks!
        int flavor = (tid < 8) ? 0 : ((tid < 12) ? 1 : 2);
        int tenure_base = 3 + (tid % 5) * 2;
        double p_rw = 0.01 + 0.015 * (tid % 6);
        double T_init = 1.2 + 0.5 * (tid % 4);
        double T_min = 0.05;

        std::vector<uint8_t> x(k);
        std::vector<int16_t> cnt(D * C, 0);
        std::vector<uint32_t> tabu(k * v, 0);
        std::vector<int> miss_pos(D * C, -1);
        std::vector<uint16_t> miss_list;
        miss_list.reserve(D * C);

        auto rebuild = [&]() {
            std::fill(cnt.begin(), cnt.end(), 0);
            std::fill(miss_pos.begin(), miss_pos.end(), -1);
            miss_list.clear();
            for (int d = 1; d <= D; ++d) {
                int16_t* ca = &cnt[(d - 1) * C];
                for (int i = 0; i < k; ++i) {
                    int j = i + d; if (j >= k) j -= k;
                    int8_t cd = CODE[x[i]][x[j]];
                    if (cd >= 0) ca[cd]++;
                }
                for (int c = start_cd; c < C; ++c) {
                    if (ca[c] == 0) {
                        int idx = (d - 1) * C + c;
                        miss_pos[idx] = (int)miss_list.size();
                        miss_list.push_back((uint16_t)idx);
                    }
                }
            }
        };

        auto init_vec = [&]() {
            int mode = rng.rand_int(3);
            for (int i = 0; i < k; ++i) x[i] = (uint8_t)rng.rand_int(g);
            if (s > 0) {
                int copies = (mode == 0) ? std::max(1, (k + v / 2) / v) :
                             (mode == 1) ? std::max(1, (int)std::round(0.75 * k / v)) :
                                           std::max(1, (int)std::round(1.15 * k / v));
                if (copies * s > k / 2) copies = std::max(1, k / (2 * s));
                std::vector<int> perm(k);
                for (int i = 0; i < k; ++i) perm[i] = i;
                for (int i = k - 1; i > 0; --i) std::swap(perm[i], perm[rng.rand_int(i + 1)]);
                int pos = 0;
                for (int f = 0; f < s; ++f)
                    for (int c = 0; c < copies && pos < k; ++c)
                        x[perm[pos++]] = (uint8_t)(g + f);
            }
            rebuild();
        };

        auto add_m = [&](int idx) {
            miss_pos[idx] = (int)miss_list.size();
            miss_list.push_back((uint16_t)idx);
        };
        auto rem_m = [&](int idx) {
            int p = miss_pos[idx];
            uint16_t last = miss_list.back();
            miss_list[p] = last;
            miss_pos[last] = p;
            miss_list.pop_back();
            miss_pos[idx] = -1;
        };

        auto eval_change = [&](int pos, uint8_t nv) -> int {
            uint8_t ov = x[pos];
            if (nv == ov) return 1000000;
            int delta_miss = 0;
            for (int d = 1; d <= D; ++d) {
                int16_t* ca = &cnt[(d - 1) * C];
                int j1 = pos + d; if (j1 >= k) j1 -= k;
                int j2 = pos - d; if (j2 < 0) j2 += k;
                int8_t o1 = CODE[ov][x[j1]], n1 = CODE[nv][x[j1]];
                int8_t o2 = CODE[x[j2]][ov], n2 = CODE[x[j2]][nv];
                if (o1 >= 0) { if (--ca[o1] == 0) delta_miss++; }
                if (o2 >= 0) { if (--ca[o2] == 0) delta_miss++; }
                if (n1 >= 0) { if (ca[n1]++ == 0) delta_miss--; }
                if (n2 >= 0) { if (ca[n2]++ == 0) delta_miss--; }
                if (n2 >= 0) ca[n2]--;
                if (n1 >= 0) ca[n1]--;
                if (o2 >= 0) ca[o2]++;
                if (o1 >= 0) ca[o1]++;
            }
            return delta_miss;
        };

        auto apply_change = [&](int pos, uint8_t nv) {
            uint8_t ov = x[pos];
            if (nv == ov) return;
            for (int d = 1; d <= D; ++d) {
                int base = (d - 1) * C;
                int16_t* ca = &cnt[base];
                int j1 = pos + d; if (j1 >= k) j1 -= k;
                int j2 = pos - d; if (j2 < 0) j2 += k;
                int8_t o1 = CODE[ov][x[j1]], n1 = CODE[nv][x[j1]];
                int8_t o2 = CODE[x[j2]][ov], n2 = CODE[x[j2]][nv];
                // Track which codes changed (at most 4!)
                int8_t ch[4] = {o1, o2, n1, n2};
                uint8_t was_zero[4];
                for (int t = 0; t < 4; ++t) was_zero[t] = (ch[t] >= 0 && ca[ch[t]] == 0);
                if (o1 >= 0) ca[o1]--;
                if (o2 >= 0) ca[o2]--;
                if (n1 >= 0) ca[n1]++;
                if (n2 >= 0) ca[n2]++;
                for (int t = 0; t < 4; ++t) {
                    int8_t c = ch[t];
                    if (c < start_cd) continue;
                    int idx = base + c;
                    if (ca[c] == 0 && miss_pos[idx] == -1) add_m(idx);
                    else if (ca[c] > 0 && miss_pos[idx] != -1) rem_m(idx);
                }
            }
            x[pos] = nv;
        };

        struct Cand { int pos; uint8_t val; };
        std::vector<Cand> cands;
        cands.reserve(256);

        auto gen_fixing_cands = [&](int d, int cd) {
            cands.clear();
            // Need CODE[x[i]][x[(i+d)%k]] == cd
            for (int i = 0; i < k; ++i) {
                int j = i + d; if (j >= k) j -= k;
                uint8_t a = x[i], b = x[j];
                if (cd < g) {
                    // (b - a) mod g == cd, both < g
                    if (b < g) {
                        int na = b - cd; if (na < 0) na += g;
                        if (na != a) cands.push_back({i, (uint8_t)na});
                    }
                    if (a < g) {
                        int nb = a + cd; if (nb >= g) nb -= g;
                        if (nb != b) cands.push_back({j, (uint8_t)nb});
                    }
                } else if (cd < g + s) {
                    // a < g && b == g + (cd - g)
                    uint8_t f = (uint8_t)(cd);
                    if (b == f && a >= g) {
                        for (int na = 0; na < g; ++na) cands.push_back({i, (uint8_t)na});
                    }
                    if (a < g && b != f) cands.push_back({j, f});
                } else {
                    // a == g + (cd - g - s) && b < g
                    uint8_t f = (uint8_t)(cd - s);
                    if (a == f && b >= g) {
                        for (int nb = 0; nb < g; ++nb) cands.push_back({j, (uint8_t)nb});
                    }
                    if (b < g && a != f) cands.push_back({i, f});
                }
            }
        };

        init_vec();
        int local_best = (int)miss_list.size();
        double T = T_init;
        long long since_improve = 0;
        long long iter = 0;

        while (!found.load(std::memory_order_relaxed)) {
            int n_miss = (int)miss_list.size();
            if (n_miss == 0) {
                bool exp = false;
                if (found.compare_exchange_strong(exp, true)) {
                    #pragma omp critical
                    { best_vec = x; found_iters = iter; }
                }
                break;
            }
            if ((iter & 2047) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
                int prev = global_best.load(std::memory_order_relaxed);
                while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
            }

            if (flavor == 0) {
                // Missing-tuple-guided Tabu!
                uint16_t midx = miss_list[rng.rand_int((uint32_t)n_miss)];
                int d = midx / C + 1;
                int cd = midx % C;
                gen_fixing_cands(d, cd);
                uint32_t uiter = (uint32_t)iter;
                if (cands.empty()) {
                    int pos = rng.rand_int(k);
                    apply_change(pos, (uint8_t)rng.rand_int(v));
                } else if (rng.rand_double() < p_rw) {
                    auto cm = cands[rng.rand_int((uint32_t)cands.size())];
                    uint8_t ov = x[cm.pos];
                    tabu[cm.pos * v + ov] = uiter + (uint32_t)(tenure_base + rng.rand_int(8));
                    apply_change(cm.pos, cm.val);
                } else {
                    int best_d = 1000000, best_cnt = 0; Cand bm = cands[0];
                    int all_d = 1000000, all_cnt = 0; Cand am = cands[0];
                    for (const auto& cm : cands) {
                        int dm = eval_change(cm.pos, cm.val);
                        if (dm < all_d) { all_d = dm; am = cm; all_cnt = 1; }
                        else if (dm == all_d && rng.rand_int(++all_cnt) == 0) am = cm;
                        if (tabu[cm.pos * v + cm.val] <= uiter || n_miss + dm < local_best) {
                            if (dm < best_d) { best_d = dm; bm = cm; best_cnt = 1; }
                            else if (dm == best_d && rng.rand_int(++best_cnt) == 0) bm = cm;
                        }
                    }
                    Cand ch = (best_cnt > 0) ? bm : am;
                    uint8_t ov = x[ch.pos];
                    tabu[ch.pos * v + ov] = uiter + (uint32_t)(tenure_base + std::min(15, n_miss / 2) + rng.rand_int(8));
                    apply_change(ch.pos, ch.val);
                }
                int nm2 = (int)miss_list.size();
                if (nm2 < local_best) { local_best = nm2; since_improve = 0; }
                else since_improve++;
                if (since_improve > 40000) {
                    // Perturbation kick or restart
                    if (rng.rand_int(3) == 0) {
                        init_vec();
                        std::fill(tabu.begin(), tabu.end(), 0);
                    } else {
                        for (int q = 0; q < 4 + (int)rng.rand_int(5); ++q)
                            apply_change(rng.rand_int(k), (uint8_t)rng.rand_int(v));
                    }
                    since_improve = 0;
                }
            } else if (flavor == 1) {
                // Missing-tuple-guided SA!
                uint16_t midx = miss_list[rng.rand_int((uint32_t)n_miss)];
                int d = midx / C + 1, cd = midx % C;
                gen_fixing_cands(d, cd);
                if (!cands.empty()) {
                    auto cm = cands[rng.rand_int((uint32_t)cands.size())];
                    int dm = eval_change(cm.pos, cm.val);
                    if (dm <= 0 || rng.rand_double() < std::exp(-dm / T)) {
                        apply_change(cm.pos, cm.val);
                        int nm2 = (int)miss_list.size();
                        if (nm2 < local_best) { local_best = nm2; since_improve = 0; }
                        else since_improve++;
                    } else since_improve++;
                }
                T *= 0.999985;
                if (T < T_min) {
                    if (since_improve > 300000) { init_vec(); T = T_init; since_improve = 0; }
                    else T = T_init * 0.5;
                }
            } else {
                // Full-neighborhood steepest Tabu
                uint32_t uiter = (uint32_t)iter;
                int best_d = 1000000, best_cnt = 0, bp = 0; uint8_t bv = 0;
                int all_d = 1000000, all_cnt = 0, ap = 0; uint8_t av = 0;
                for (int pos = 0; pos < k; ++pos) {
                    uint8_t ov = x[pos];
                    for (int nv = 0; nv < v; ++nv) {
                        if (nv == ov) continue;
                        int dm = eval_change(pos, (uint8_t)nv);
                        if (dm < all_d) { all_d = dm; ap = pos; av = (uint8_t)nv; all_cnt = 1; }
                        else if (dm == all_d && rng.rand_int(++all_cnt) == 0) { ap = pos; av = (uint8_t)nv; }
                        if (tabu[pos * v + nv] <= uiter || n_miss + dm < local_best) {
                            if (dm < best_d) { best_d = dm; bp = pos; bv = (uint8_t)nv; best_cnt = 1; }
                            else if (dm == best_d && rng.rand_int(++best_cnt) == 0) { bp = pos; bv = (uint8_t)nv; }
                        }
                    }
                }
                int cp = (best_cnt > 0) ? bp : ap;
                uint8_t cv = (best_cnt > 0) ? bv : av;
                uint8_t ov = x[cp];
                tabu[cp * v + ov] = uiter + (uint32_t)(tenure_base + rng.rand_int(8));
                apply_change(cp, cv);
                int nm2 = (int)miss_list.size();
                if (nm2 < local_best) { local_best = nm2; since_improve = 0; }
                else since_improve++;
                if (since_improve > 8000) {
                    init_vec();
                    std::fill(tabu.begin(), tabu.end(), 0);
                    since_improve = 0;
                }
            }
            iter++;
        }
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!found.load()) {
        printf("FAIL v=%d k=%d s=%d addc=%d best_miss=%d [%.2fs]\n",
               v, k, s, add_const, global_best.load(), dt);
        return 1;
    }

    int m = k + add_const;
    printf("STARTER_OK v=%d k=%d s=%d addc=%d m*g=%d iters=%lld [%.2fs]\n",
           v, k, s, add_const, m * g, found_iters, dt);

    std::vector<uint8_t> full;
    full.reserve((size_t)(m * g + 200) * k);
    if (add_const) {
        for (int d = 0; d < g; ++d)
            for (int c = 0; c < k; ++c) full.push_back((uint8_t)d);
    }
    for (int shift = 0; shift < k; ++shift) {
        for (int d = 0; d < g; ++d) {
            for (int c = 0; c < k; ++c) {
                uint8_t val = best_vec[(shift + c) % k];
                full.push_back((val < g) ? (uint8_t)((val + d) % g) : val);
            }
        }
    }

    int N_s = 0;
    std::vector<uint8_t> extra;
    if (s == 1) {
        N_s = 1;
        extra.assign(k, 0);
    } else if (s >= 2) {
        int num_pairs = k * (k - 1) / 2;
        int s2 = s * s;
        std::vector<uint8_t> need((size_t)num_pairs * s2, 1);
        int pid = 0, rem_cnt = num_pairs * s2;
        for (int c1 = 0; c1 < k; ++c1) {
            for (int c2 = c1 + 1; c2 < k; ++c2) {
                int delta = c2 - c1;
                for (int i = 0; i < k; ++i) {
                    uint8_t a = best_vec[i], b = best_vec[(i + delta) % k];
                    if (a >= g && b >= g) {
                        int idx = pid * s2 + (a - g) * s + (b - g);
                        if (need[idx]) { need[idx] = 0; rem_cnt--; }
                    }
                }
                pid++;
            }
        }
        int est = s * s + (int)(s * s * 0.45 * std::log((double)std::max(k, 3)));
        if (s == 2) est = 10;
        if (s == 3) est = 20;
        if (s == 4) est = 36;
        if (s == 5) est = 54;
        if (s == 6) est = 76;
        if (s == 7) est = 96;
        if (s == 8) est = 120;
        if (s == 9) est = 150;
        int cur = est;
        while (!solve_residual_fixed(s, k, cur, need, extra, 20000000LL, 2.0, threads, base_seed + cur)) {
            cur += std::max(2, s);
            if (cur > 400) { printf("RESIDUAL_FAIL\n"); return 2; }
        }
        N_s = cur;
        while (N_s > 0) {
            std::vector<uint8_t> cand;
            if (solve_residual_fixed(s, k, N_s - 1, need, cand, 10000000LL, 1.2, threads, base_seed + N_s * 37)) {
                N_s--; extra = cand;
            } else break;
        }
        printf("RESIDUAL_OK s=%d rem_pairs=%d/%d N_s=%d\n", s, rem_cnt, num_pairs * s2, N_s);
    }

    for (int r = 0; r < N_s; ++r)
        for (int c = 0; c < k; ++c)
            full.push_back((uint8_t)(g + extra[r * k + c]));

    int N = m * g + N_s;
    bool ok = verify_t2(full, N, k, v);
    double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("FINAL %s CA(%d; 2, %d, %d) [s=%d addc=%d N_s=%d] [%.2fs]\n",
           ok ? "VALID" : "INVALID", N, k, v, s, add_const, N_s, dt_tot);
    if (ok && !out_path.empty()) write_ca(out_path, full, N, k);
    return ok ? 0 : 3;
}
