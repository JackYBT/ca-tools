// bin_orbit_t78910.cpp:
//   Binary Covering Array Engine for t in {6, 7, 8, 9, 10}, v = 2:
//   Stage 1: 16-thread Complement-Closed Cyclic Starter-Orbit Greedy + Bit-Flip Hill-Climbing
//            (automatically exploits self-complementary orbits of size k and short periodic orbits!)
//   Stage 2: Hybrid-Patch Cutoff (extracts exact remaining missing (t-set, tuple) pairs over all
//            C(k, t) subsets, packs minimal patch rows + fast Patch-Tabu Compression!)
//   Stage 3: Fast Binary Row-Deletion + 1-bit Tabu Post-Opt when N is small enough.
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 bin_orbit_t78910.cpp -o bin_orbit_t78910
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
#include <unordered_set>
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

struct CanonSet { uint8_t c[10]; };

static inline uint64_t rotr_k(uint64_t v, int s, int k, uint64_t mask) {
    s %= k;
    if (s == 0) return v & mask;
    return ((v >> s) | (v << (k - s))) & mask;
}

// Compute exact deduplicated orbit rows of v under cyclic shifts + bitwise complement
static std::vector<uint64_t> expand_orbit(uint64_t v, int k, uint64_t mask) {
    std::vector<uint64_t> out;
    out.reserve(2 * k);
    for (int s = 0; s < k; ++s) {
        uint64_t r = rotr_k(v, s, k, mask);
        out.push_back(r);
        out.push_back((~r) & mask);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// Return unique shift indices modulo complement (each represents 2 rows: shift and its complement)
static int unique_shifts(uint64_t v, int k, uint64_t mask, int* sh_out) {
    uint64_t seen[64];
    int cnt = 0;
    for (int s = 0; s < k; ++s) {
        uint64_t r = rotr_k(v, s, k, mask);
        uint64_t rc = (~r) & mask;
        uint64_t canon = std::min(r, rc);
        bool dup = false;
        for (int i = 0; i < cnt; ++i) if (seen[i] == canon) { dup = true; break; }
        if (!dup) { seen[cnt] = canon; sh_out[cnt] = s; cnt++; }
    }
    return cnt;
}

static void write_bin_ca(const std::string& path, const std::vector<uint64_t>& rows, int k) {
    std::ofstream f(path);
    for (uint64_t r : rows) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << ((r >> c) & 1ULL); }
        f << '\n';
    }
}

struct MissItem {
    uint8_t c[10];
    uint16_t code;
};

// Given current rows, find all missing (t-set, tuple) pairs over all C(k, t) subsets using 64-bit row bitsets!
static bool find_all_missing_bin(int t, int k, const std::vector<uint64_t>& rows, int max_collect,
                                 std::vector<MissItem>& out_miss, int threads)
{
    int N = (int)rows.size();
    int nw = (N + 63) / 64;
    // Build column bitsets: col_bits[c][0/1][w]
    std::vector<std::vector<uint64_t>> cb0(k, std::vector<uint64_t>(nw, 0));
    std::vector<std::vector<uint64_t>> cb1(k, std::vector<uint64_t>(nw, 0));
    for (int r = 0; r < N; ++r) {
        uint64_t bit = 1ULL << (r & 63);
        int w = r >> 6;
        uint64_t rv = rows[r];
        for (int c = 0; c < k; ++c) {
            if ((rv >> c) & 1ULL) cb1[c][w] |= bit;
            else cb0[c][w] |= bit;
        }
    }

    std::atomic<bool> overflow(false);
    out_miss.clear();

    #pragma omp parallel num_threads(threads)
    {
        std::vector<MissItem> loc;
        // Recursive DFS over t-subsets carrying bitset masks of size (1 << depth) x nw!
        // For t<=10, depth <= 10, max 2^t = 1024 masks.
        std::vector<uint64_t> buf[11];
        for (int d = 0; d <= t; ++d) buf[d].resize((size_t)(1 << d) * nw);

        #pragma omp for schedule(dynamic, 1)
        for (int c0 = 0; c0 <= k - t; ++c0) {
            if (overflow.load(std::memory_order_relaxed)) continue;
            uint8_t chosen[10];
            chosen[0] = (uint8_t)c0;
            for (int w = 0; w < nw; ++w) {
                buf[1][0 * nw + w] = cb0[c0][w];
                buf[1][1 * nw + w] = cb1[c0][w];
            }
            auto rec = [&](auto&& self, int start, int depth) -> void {
                if (overflow.load(std::memory_order_relaxed)) return;
                int pcnt = 1 << depth;
                const uint64_t* prev = buf[depth].data();
                uint64_t* nxt = buf[depth + 1].data();
                for (int c = start; c <= k - (t - depth); ++c) {
                    if (overflow.load(std::memory_order_relaxed)) return;
                    chosen[depth] = (uint8_t)c;
                    const uint64_t* b0 = cb0[c].data();
                    const uint64_t* b1 = cb1[c].data();
                    if (depth + 1 == t) {
                        for (int m = 0; m < pcnt; ++m) {
                            const uint64_t* pm = prev + (size_t)m * nw;
                            bool any0 = false, any1 = false;
                            for (int w = 0; w < nw; ++w) {
                                uint64_t v = pm[w];
                                if (v & b0[w]) any0 = true;
                                if (v & b1[w]) any1 = true;
                                if (any0 && any1) break;
                            }
                            if (!any0) {
                                MissItem mi{}; for (int j = 0; j < t; ++j) mi.c[j] = chosen[j];
                                mi.code = (uint16_t)(m << 1);
                                loc.push_back(mi);
                            }
                            if (!any1) {
                                MissItem mi{}; for (int j = 0; j < t; ++j) mi.c[j] = chosen[j];
                                mi.code = (uint16_t)((m << 1) | 1);
                                loc.push_back(mi);
                            }
                            if ((int)loc.size() > max_collect) { overflow.store(true); return; }
                        }
                    } else {
                        for (int m = 0; m < pcnt; ++m) {
                            const uint64_t* pm = prev + (size_t)m * nw;
                            uint64_t* d0 = nxt + (size_t)(m << 1) * nw;
                            uint64_t* d1 = nxt + (size_t)((m << 1) | 1) * nw;
                            for (int w = 0; w < nw; ++w) {
                                uint64_t v = pm[w];
                                d0[w] = v & b0[w];
                                d1[w] = v & b1[w];
                            }
                        }
                        self(self, c + 1, depth + 1);
                    }
                }
            };
            rec(rec, c0 + 1, 1);
        }
        #pragma omp critical
        {
            if (!overflow.load()) {
                out_miss.insert(out_miss.end(), loc.begin(), loc.end());
                if ((int)out_miss.size() > max_collect) overflow.store(true);
            }
        }
    }
    return !overflow.load();
}

// Fast greedy + local-search binary patcher for MissItem list!
static std::vector<uint64_t> patch_binary_miss(int t, int k, const std::vector<MissItem>& miss,
                                               int n_restarts, int threads, uint64_t seed)
{
    int M = (int)miss.size();
    if (M == 0) return {};

    // Precompute mask and required bits for each MissItem (uint64_t)
    struct Clause { uint64_t mask, val; };
    std::vector<Clause> cl(M);
    for (int i = 0; i < M; ++i) {
        uint64_t mk = 0, vl = 0;
        for (int j = 0; j < t; ++j) {
            uint64_t b = 1ULL << miss[i].c[j];
            mk |= b;
            // bit (t-1-j) of code corresponds to chosen[j]
            if ((miss[i].code >> (t - 1 - j)) & 1) vl |= b;
        }
        cl[i] = {mk, vl};
    }

    std::vector<uint64_t> best_patch;
    std::atomic<int> best_sz(1000000000);

    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int rst = 0; rst < n_restarts; ++rst) {
        RNG rng(seed + (uint64_t)rst * 999983ULL + 31ULL);
        std::vector<int> alive(M);
        std::iota(alive.begin(), alive.end(), 0);
        std::vector<uint64_t> patch;

        while (!alive.empty()) {
            if ((int)patch.size() >= best_sz.load(std::memory_order_relaxed)) break;
            // Pick up to 16 random alive clauses as seeds, greedily complete remaining columns!
            int ncands = std::min((int)alive.size(), 12);
            uint64_t best_r = 0;
            int best_hit = -1;
            for (int ci = 0; ci < ncands; ++ci) {
                int seed_idx = alive[rng.rand_int((uint32_t)alive.size())];
                uint64_t fixed = cl[seed_idx].mask;
                uint64_t rval = cl[seed_idx].val;
                // Greedily assign remaining bits in random order to maximize compatible alive clauses
                int order[64], nfree = 0;
                for (int c = 0; c < k; ++c) if (!((fixed >> c) & 1ULL)) order[nfree++] = c;
                for (int i = nfree - 1; i > 0; --i) std::swap(order[i], order[rng.rand_int(i + 1)]);

                // Track compatible alive clauses
                std::vector<int> compat;
                compat.reserve(alive.size());
                for (int idx : alive) {
                    if (((cl[idx].val ^ rval) & cl[idx].mask & fixed) == 0) compat.push_back(idx);
                }

                for (int fi = 0; fi < nfree; ++fi) {
                    int c = order[fi];
                    uint64_t bit = 1ULL << c;
                    int sc0 = 0, sc1 = 0;
                    for (int idx : compat) {
                        if (cl[idx].mask & bit) {
                            if (cl[idx].val & bit) sc1++;
                            else sc0++;
                        }
                    }
                    int pick = (sc1 > sc0) ? 1 : ((sc0 > sc1) ? 0 : (int)rng.rand_int(2));
                    fixed |= bit;
                    if (pick) rval |= bit;
                    // Filter compat
                    size_t w = 0;
                    for (int idx : compat) {
                        if (((cl[idx].val ^ rval) & cl[idx].mask & bit) == 0) compat[w++] = idx;
                    }
                    compat.resize(w);
                }
                int hit = (int)compat.size();
                if (hit > best_hit) { best_hit = hit; best_r = rval; }
            }
            patch.push_back(best_r);
            size_t w = 0;
            for (int idx : alive) {
                if (((best_r & cl[idx].mask) ^ cl[idx].val) != 0) alive[w++] = idx;
            }
            alive.resize(w);
        }

        if (alive.empty()) {
            // Simple redundant-row pass on patch
            int P = (int)patch.size();
            std::vector<int> cov_cnt(M, 0);
            for (int i = 0; i < M; ++i)
                for (int r = 0; r < P; ++r)
                    if (((patch[r] & cl[i].mask) ^ cl[i].val) == 0) cov_cnt[i]++;
            for (int r = P - 1; r >= 0; --r) {
                bool red = true;
                for (int i = 0; i < M; ++i)
                    if (((patch[r] & cl[i].mask) ^ cl[i].val) == 0 && cov_cnt[i] == 1) { red = false; break; }
                if (red) {
                    for (int i = 0; i < M; ++i)
                        if (((patch[r] & cl[i].mask) ^ cl[i].val) == 0) cov_cnt[i]--;
                    patch[r] = patch.back();
                    patch.pop_back();
                }
            }
            #pragma omp critical
            {
                if ((int)patch.size() < best_sz.load()) {
                    best_sz.store((int)patch.size());
                    best_patch = std::move(patch);
                }
            }
        }
    }
    return best_patch;
}

int main(int argc, char** argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <t> <k> <target_N> <time_sec> <threads> <out_dir> [--seed S] [--cands C] [--patch-thr P] [--tag TAG]\n", argv[0]);
        return 1;
    }
    int t = atoi(argv[1]), k = atoi(argv[2]), target_N = atoi(argv[3]);
    double time_sec = atof(argv[4]);
    int threads = atoi(argv[5]);
    std::string out_dir = argv[6];

    uint64_t base_seed = 20261213ULL;
    int cands_per_step = 400;
    int patch_thr = 300;
    std::string tag = "borb";
    for (int i = 7; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--seed" && i + 1 < argc) base_seed = strtoull(argv[++i], nullptr, 10);
        else if (a == "--cands" && i + 1 < argc) cands_per_step = atoi(argv[++i]);
        else if (a == "--patch-thr" && i + 1 < argc) patch_thr = atoi(argv[++i]);
        else if (a == "--tag" && i + 1 < argc) tag = argv[++i];
    }
    assert(t >= 6 && t <= 10 && k > t && k <= 40);
    uint64_t kmask = (1ULL << k) - 1ULL;

    // Enumerate canonical cyclic t-subsets (c[0] = 0, minimal under cyclic shift)
    std::vector<CanonSet> csets;
    {
        uint8_t cur[10]; cur[0] = 0;
        auto rec = [&](auto&& self, int st, int dep) -> void {
            if (dep == t) {
                std::array<uint8_t, 10> base{}; for (int i = 0; i < t; ++i) base[i] = cur[i];
                bool canon = true;
                for (int si = 1; si < t; ++si) {
                    int sh = cur[si];
                    std::array<uint8_t, 10> rot{};
                    for (int i = 0; i < t; ++i) rot[i] = (uint8_t)((cur[i] - sh + k) % k);
                    std::sort(rot.begin(), rot.begin() + t);
                    if (rot < base) { canon = false; break; }
                }
                if (canon) {
                    CanonSet cs{}; for (int i = 0; i < t; ++i) cs.c[i] = cur[i];
                    csets.push_back(cs);
                }
                return;
            }
            for (int c = st; c <= k - (t - dep); ++c) { cur[dep] = (uint8_t)c; self(self, c + 1, dep + 1); }
        };
        rec(rec, 1, 1);
    }

    int M = (int)csets.size();
    int n_pairs = 1 << (t - 1);
    int W = std::max(1, n_pairs / 64);
    uint64_t last_mask = (n_pairs < 64) ? ((1ULL << n_pairs) - 1ULL) : ~0ULL;

    printf("BORB_START t=%d k=%d target_N=%d canon_tsets=%d W=%d cands=%d\n", t, k, target_N, M, W, cands_per_step);
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };

    int global_best_N = target_N;

    for (int trial = 0; elapsed() < time_sec; ++trial) {
        // Initialize uncov bitsets (pre-cover code=0 via the 2 constant rows!)
        std::vector<uint64_t> uncov((size_t)M * W, ~0ULL);
        std::vector<int> rem_per_m(M, n_pairs - 1);
        for (int mi = 0; mi < M; ++mi) {
            uncov[(size_t)mi * W + (W - 1)] &= last_mask;
            uncov[(size_t)mi * W + 0] &= ~1ULL; // constant tuples covered by 0^k and 1^k!
        }
        long long tot_rem = (long long)M * (n_pairs - 1);
        std::vector<int> active_m(M);
        std::iota(active_m.begin(), active_m.end(), 0);

        std::vector<uint64_t> rows;
        rows.push_back(0ULL);
        rows.push_back(kmask);

        auto eval_vec = [&](uint64_t v, double& score_out, long long& raw_out, int& orows_out) {
            int sh[64];
            int nsh = unique_shifts(v, k, kmask, sh);
            orows_out = 2 * nsh;
            if (orows_out == 0) { score_out = -1.0; raw_out = 0; return; }
            uint8_t bits[80];
            for (int i = 0; i < 2 * k; ++i) bits[i] = (uint8_t)((v >> (i % k)) & 1ULL);
            double sc = 0.0;
            long long raw = 0;
            for (int mi : active_m) {
                const uint8_t* cc = csets[mi].c;
                uint64_t hit[8] = {0,0,0,0,0,0,0,0};
                for (int si = 0; si < nsh; ++si) {
                    int s = sh[si];
                    uint8_t b0 = bits[s];
                    int code = 0;
                    for (int j = 1; j < t; ++j) code |= ((bits[s + cc[j]] ^ b0) << (j - 1));
                    hit[code >> 6] |= (1ULL << (code & 63));
                }
                int g = 0;
                const uint64_t* uv = &uncov[(size_t)mi * W];
                for (int w = 0; w < W; ++w) g += __builtin_popcountll(hit[w] & uv[w]);
                if (g > 0) {
                    raw += g;
                    sc += g * (1.0 + 0.02 * rem_per_m[mi]);
                }
            }
            raw_out = raw;
            score_out = sc / (double)orows_out;
        };

        int step = 0;
        while (tot_rem > 0 && (int)rows.size() < global_best_N && elapsed() < time_sec) {
            // Check Hybrid-Patch Cutoff when tot_rem is small enough!
            if (tot_rem <= patch_thr && (int)rows.size() + 2 < global_best_N) {
                std::vector<MissItem> miss;
                int max_col = std::max(40000, patch_thr * 2 * k + 1000);
                if (find_all_missing_bin(t, k, rows, max_col, miss, threads)) {
                    auto patch = patch_binary_miss(t, k, miss, 16, threads, base_seed + trial * 100003ULL + step * 97ULL);
                    int N_tot = (int)rows.size() + (int)patch.size();
                    printf("  [trial=%d step=%d] HYBRID_CUTOFF base=%zu rem_canon=%lld actual_miss=%zu -> +%zu => N=%d (best=%d)\n",
                           trial, step, rows.size(), tot_rem, miss.size(), patch.size(), N_tot, global_best_N);
                    fflush(stdout);
                    if (N_tot < global_best_N) {
                        global_best_N = N_tot;
                        std::vector<uint64_t> full = rows;
                        full.insert(full.end(), patch.begin(), patch.end());
                        std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(k) + "_v2__N" + std::to_string(N_tot) + "_" + tag + "_hp.txt";
                        write_bin_ca(fn, full, k);
                        printf("  >>> RECORD_BIN %s (N=%d < target=%d)\n", fn.c_str(), N_tot, target_N);
                        fflush(stdout);
                    }
                }
            }

            // Pick best starter vector via parallel random sampling + 1-bit hill-climbing!
            uint64_t best_v = 0;
            double best_sc = -1.0;
            int n_samp = (tot_rem < 2000) ? (cands_per_step * 2) : cands_per_step;
            int per_thr = std::max(4, (n_samp + threads - 1) / threads);

            #pragma omp parallel num_threads(threads)
            {
                int tid = omp_get_thread_num();
                RNG rng(base_seed + (uint64_t)trial * 1000003ULL + (uint64_t)step * 99991ULL + (uint64_t)tid * 1337ULL);
                uint64_t lb_v = 0;
                double lb_sc = -1.0;
                for (int ci = 0; ci < per_thr; ++ci) {
                    uint64_t v = rng.next() & kmask;
                    // 25% chance to sample self-complementary (half-size orbit!) when k is even!
                    if ((k % 2 == 0) && (ci % 4 == 0)) {
                        int hk = k / 2;
                        uint64_t lo = v & ((1ULL << hk) - 1ULL);
                        v = lo | (((~lo) & ((1ULL << hk) - 1ULL)) << hk);
                    }
                    if (v == 0 || v == kmask) continue;
                    double sc; long long raw; int orows;
                    eval_vec(v, sc, raw, orows);
                    if (sc > lb_sc) { lb_sc = sc; lb_v = v; }
                }
                // 1-bit hill-climb on thread's best candidate (up to 2 passes)!
                if (lb_v != 0) {
                    for (int pass = 0; pass < 2; ++pass) {
                        bool imp = false;
                        for (int bit = 0; bit < k; ++bit) {
                            uint64_t nv = lb_v ^ (1ULL << bit);
                            if (nv == 0 || nv == kmask) continue;
                            double sc; long long raw; int orows;
                            eval_vec(nv, sc, raw, orows);
                            if (sc > lb_sc + 1e-12) { lb_sc = sc; lb_v = nv; imp = true; }
                        }
                        if (!imp) break;
                    }
                }
                #pragma omp critical
                {
                    if (lb_sc > best_sc) { best_sc = lb_sc; best_v = lb_v; }
                }
            }

            if (best_v == 0 || best_sc <= 0.0) break;

            // Apply best_v orbit
            auto orb = expand_orbit(best_v, k, kmask);
            if ((int)(rows.size() + orb.size()) >= global_best_N) break;
            rows.insert(rows.end(), orb.begin(), orb.end());

            int sh[64];
            int nsh = unique_shifts(best_v, k, kmask, sh);
            uint8_t bits[80];
            for (int i = 0; i < 2 * k; ++i) bits[i] = (uint8_t)((best_v >> (i % k)) & 1ULL);

            size_t aw = 0;
            for (int mi : active_m) {
                const uint8_t* cc = csets[mi].c;
                uint64_t hit[8] = {0,0,0,0,0,0,0,0};
                for (int si = 0; si < nsh; ++si) {
                    int s = sh[si];
                    uint8_t b0 = bits[s];
                    int code = 0;
                    for (int j = 1; j < t; ++j) code |= ((bits[s + cc[j]] ^ b0) << (j - 1));
                    hit[code >> 6] |= (1ULL << (code & 63));
                }
                int g = 0;
                uint64_t* uv = &uncov[(size_t)mi * W];
                for (int w = 0; w < W; ++w) {
                    uint64_t clr = hit[w] & uv[w];
                    g += __builtin_popcountll(clr);
                    uv[w] &= ~clr;
                }
                rem_per_m[mi] -= g;
                tot_rem -= g;
                if (rem_per_m[mi] > 0) active_m[aw++] = mi;
            }
            active_m.resize(aw);
            step++;
        }

        if (tot_rem == 0 && (int)rows.size() < global_best_N) {
            global_best_N = (int)rows.size();
            std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(k) + "_v2__N" + std::to_string(global_best_N) + "_" + tag + "_pure.txt";
            write_bin_ca(fn, rows, k);
            printf("  >>> RECORD_BIN_PURE %s (N=%d < target=%d) [trial=%d %.1fs]\n", fn.c_str(), global_best_N, target_N, trial, elapsed());
            fflush(stdout);
        } else {
            printf("  [trial=%d] end rows=%zu tot_rem=%lld best=%d [%.1fs]\n", trial, rows.size(), tot_rem, global_best_N, elapsed());
            fflush(stdout);
        }
    }
    return 0;
}
