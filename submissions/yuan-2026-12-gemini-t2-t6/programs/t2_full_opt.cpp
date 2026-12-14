// Ultra-fast full-array t=2 CA optimizer:
//   - reduce: iterative minimum-unique-loss row deletion + 16-thread missing-tuple-guided tabu repair
//   - extend: column extension (k -> k+1) with optional +add_rows + 16-thread missing-tuple-guided tabu repair
//   - solve:  direct from-scratch or seeded missing-tuple-guided tabu repair at fixed (N, k, v)
// Compile: g++ -O3 -march=native -fopenmp t2_full_opt.cpp -o t2_full_opt
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <omp.h>
#include <sstream>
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

bool read_ca(const std::string& path, int k, int v, std::vector<uint8_t>& arr, int& N) {
    std::ifstream f(path);
    if (!f) return false;
    arr.clear();
    std::string line;
    N = 0;
    while (std::getline(f, line)) {
        size_t p = line.find_first_not_of(" \t\r\n");
        if (p == std::string::npos || line[p] == '#') continue;
        std::istringstream iss(line);
        int x, cnt = 0;
        while (iss >> x) {
            if (x < 0 || x >= v) return false;
            arr.push_back((uint8_t)x);
            cnt++;
        }
        if (cnt != k) return false;
        N++;
    }
    return N > 0;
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

// Compute unique-loss per row of a valid CA
std::vector<int> compute_row_losses(const std::vector<uint8_t>& arr, int N, int k, int v) {
    int v2 = v * v;
    std::vector<int> loss(N, 0);
    std::vector<uint16_t> cnt(v2);
    std::vector<int> who(v2);
    for (int c1 = 0; c1 < k; ++c1) {
        for (int c2 = c1 + 1; c2 < k; ++c2) {
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int r = 0; r < N; ++r) {
                int idx = arr[r * k + c1] * v + arr[r * k + c2];
                cnt[idx]++;
                who[idx] = r;
            }
            for (int idx = 0; idx < v2; ++idx) {
                if (cnt[idx] == 1) loss[who[idx]]++;
            }
        }
    }
    return loss;
}

// Multi-threaded missing-tuple-guided tabu repair starting from per-thread seeds!
bool repair_t2_multi(const std::vector<std::vector<uint8_t>>& seeds, int N, int k, int v,
                     double time_sec, int threads, uint64_t base_seed,
                     std::vector<uint8_t>& out_arr, int& best_miss_out,
                     int focus_col = -1, int focus_rows_from = -1) {
    int v2 = v * v;
    int num_pairs = k * (k - 1) / 2;
    std::vector<int> pair_idx(k * k, -1);
    int pid = 0;
    for (int c1 = 0; c1 < k; ++c1)
        for (int c2 = c1 + 1; c2 < k; ++c2)
            pair_idx[c1 * k + c2] = pid++;

    std::atomic<bool> found(false);
    std::atomic<int> global_best(1000000000);
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        RNG rng(base_seed + (uint64_t)tid * 1000003ULL + 19ULL);

        std::vector<uint8_t> A = seeds[tid % seeds.size()];
        // Diverse hyperparameters across threads
        double p_rw = 0.004 + 0.005 * (tid % 8);
        int tenure_base = 3 + (tid % 5) * 3;
        int tenure_span = 5 + (tid % 4) * 4;
        // Some threads start with small random perturbation to escape symmetric traps
        if (tid >= (int)seeds.size() && (tid % 3 == 2)) {
            int npert = 3 + (tid % 5) * 2;
            for (int p = 0; p < npert; ++p) {
                int r = rng.rand_int(N), c = rng.rand_int(k);
                A[r * k + c] = (uint8_t)rng.rand_int(v);
            }
        }
        // Optional initial focus phase on new column / new rows for half the threads
        int unfreeze_iter = (focus_col >= 0 && (tid % 2 == 1)) ? (2000 + (tid % 4) * 3000) : 0;

        // cnt[c1 * k * v2 + c2 * v2 + a*v + b]
        std::vector<uint16_t> cnt((size_t)k * k * v2, 0);
        for (int r = 0; r < N; ++r) {
            const uint8_t* row = &A[r * k];
            for (int c1 = 0; c1 < k; ++c1) {
                int av = row[c1] * v;
                uint16_t* c1p = &cnt[(size_t)c1 * k * v2];
                for (int c2 = 0; c2 < k; ++c2) {
                    if (c1 == c2) continue;
                    c1p[(size_t)c2 * v2 + av + row[c2]]++;
                }
            }
        }

        std::vector<int> miss_pos((size_t)num_pairs * v2, -1);
        std::vector<uint32_t> miss_list;
        miss_list.reserve(65536);
        // Pack (c1, c2, ab): c1 up to 511 (9 bits), c2 up to 511 (9 bits), ab up to 1023 (10 bits) -> 28 bits!
        for (int c1 = 0; c1 < k; ++c1) {
            for (int c2 = c1 + 1; c2 < k; ++c2) {
                int p = pair_idx[c1 * k + c2];
                const uint16_t* cc = &cnt[(size_t)c1 * k * v2 + (size_t)c2 * v2];
                for (int ab = 0; ab < v2; ++ab) {
                    if (cc[ab] == 0) {
                        miss_pos[(size_t)p * v2 + ab] = (int)miss_list.size();
                        miss_list.push_back(((uint32_t)c1 << 19) | ((uint32_t)c2 << 10) | (uint32_t)ab);
                    }
                }
            }
        }
        int n_miss = (int)miss_list.size();
        int local_best = n_miss;
        {
            int prev = global_best.load(std::memory_order_relaxed);
            while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
        }

        // Maintain per-(col, val) list of rows! HUGE SPEEDUP for large N (N=1000, v=25 -> only ~40 rows instead of 1000!!)
        std::vector<std::vector<int>> col_val_rows(k * v);
        std::vector<int> pos_in_cvr(N * k);
        for (int r = 0; r < N; ++r) {
            for (int c = 0; c < k; ++c) {
                int cv = c * v + A[r * k + c];
                pos_in_cvr[r * k + c] = (int)col_val_rows[cv].size();
                col_val_rows[cv].push_back(r);
            }
        }

        std::vector<uint32_t> tabu((size_t)N * k * v, 0);

        auto add_m = [&](int c1, int c2, int ab) {
            int p = pair_idx[c1 * k + c2];
            miss_pos[(size_t)p * v2 + ab] = (int)miss_list.size();
            miss_list.push_back(((uint32_t)c1 << 19) | ((uint32_t)c2 << 10) | (uint32_t)ab);
        };
        auto rem_m = [&](int c1, int c2, int ab) {
            int p = pair_idx[c1 * k + c2];
            int idx = miss_pos[(size_t)p * v2 + ab];
            uint32_t last = miss_list.back();
            miss_list[idx] = last;
            int lc1 = (int)(last >> 19);
            int lc2 = (int)((last >> 10) & 511);
            int lab = (int)(last & 1023);
            miss_pos[(size_t)pair_idx[lc1 * k + lc2] * v2 + lab] = idx;
            miss_list.pop_back();
            miss_pos[(size_t)p * v2 + ab] = -1;
        };

        auto eval_move = [&](int r, int c, uint8_t nv) -> int {
            uint8_t ov = A[r * k + c];
            if (nv == ov) return 1000000;
            int delta = 0;
            const uint8_t* row = &A[r * k];
            const uint16_t* cnt_c = &cnt[(size_t)c * k * v2];
            int ovv = ov * v, nvv = nv * v;
            for (int c2 = 0; c2 < k; ++c2) {
                if (c2 == c) continue;
                uint8_t b = row[c2];
                const uint16_t* cc = cnt_c + (size_t)c2 * v2;
                if (cc[ovv + b] == 1) delta++;
                if (cc[nvv + b] == 0) delta--;
            }
            return delta;
        };

        auto apply_move = [&](int r, int c, uint8_t nv, uint32_t iter) {
            uint8_t ov = A[r * k + c];
            if (ov == nv) return;
            // Update col_val_rows
            {
                auto& vec_old = col_val_rows[c * v + ov];
                int idx = pos_in_cvr[r * k + c];
                int last_r = vec_old.back();
                vec_old[idx] = last_r;
                pos_in_cvr[last_r * k + c] = idx;
                vec_old.pop_back();

                auto& vec_new = col_val_rows[c * v + nv];
                pos_in_cvr[r * k + c] = (int)vec_new.size();
                vec_new.push_back(r);
            }
            A[r * k + c] = nv;
            int ten = tenure_base + std::min(30, n_miss / 3) + (int)rng.rand_int(tenure_span);
            tabu[((size_t)r * k + c) * v + ov] = iter + (uint32_t)ten;

            const uint8_t* row = &A[r * k];
            uint16_t* cnt_c = &cnt[(size_t)c * k * v2];
            int ovv = ov * v, nvv = nv * v;

            for (int c2 = 0; c2 < k; ++c2) {
                if (c2 == c) continue;
                uint8_t b = row[c2];
                int oab = ovv + b;
                int nab = nvv + b;
                int roab = b * v + ov;
                int rnab = b * v + nv;
                uint16_t& v1 = cnt_c[(size_t)c2 * v2 + oab];
                v1--;
                cnt[(size_t)c2 * k * v2 + (size_t)c * v2 + roab]--;
                if (v1 == 0) {
                    if (c < c2) add_m(c, c2, oab);
                    else add_m(c2, c, roab);
                }
                uint16_t& v2c = cnt_c[(size_t)c2 * v2 + nab];
                if (v2c == 0) {
                    if (c < c2) rem_m(c, c2, nab);
                    else rem_m(c2, c, rnab);
                }
                v2c++;
                cnt[(size_t)c2 * k * v2 + (size_t)c * v2 + rnab]++;
            }
            n_miss = (int)miss_list.size();
        };

        long long iter = 0;
        while (!found.load(std::memory_order_relaxed)) {
            if (n_miss == 0) {
                bool exp = false;
                if (found.compare_exchange_strong(exp, true)) {
                    #pragma omp critical
                    { out_arr = A; }
                }
                break;
            }
            if ((iter & 2047) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= time_sec) break;
            }

            uint32_t mc = miss_list[rng.rand_int((uint32_t)n_miss)];
            int c1 = (int)(mc >> 19);
            int c2 = (int)((mc >> 10) & 511);
            int ab = (int)(mc & 1023);
            uint8_t a = (uint8_t)(ab / v);
            uint8_t b = (uint8_t)(ab % v);

            const auto& rows_b = col_val_rows[c2 * v + b]; // rows where A[r][c2] == b -> edit c1 to a
            const auto& rows_a = col_val_rows[c1 * v + a]; // rows where A[r][c1] == a -> edit c2 to b
            bool frozen = (iter < unfreeze_iter);

            if (rng.rand_double() < p_rw) {
                size_t tot = rows_b.size() + rows_a.size();
                if (tot > 0) {
                    size_t pick = rng.rand_int((uint32_t)tot);
                    if (pick < rows_b.size()) apply_move(rows_b[pick], c1, a, (uint32_t)iter);
                    else apply_move(rows_a[pick - rows_b.size()], c2, b, (uint32_t)iter);
                }
                iter++;
                continue;
            }

            int best_d = 1000000, best_cnt = 0;
            int br = 0, bc = c1; uint8_t bv = a;
            int all_d = 1000000, all_cnt = 0;
            int ar = 0, ac = c1; uint8_t av = a;
            uint32_t uiter = (uint32_t)iter;

            auto scan_list = [&](const std::vector<int>& rlist, int col_edit, uint8_t val_edit) {
                for (int r : rlist) {
                    if (frozen && col_edit != focus_col && (focus_rows_from < 0 || r < focus_rows_from)) continue;
                    int d = eval_move(r, col_edit, val_edit);
                    if (d >= 1000000) continue;
                    if (d < all_d) { all_d = d; ar = r; ac = col_edit; av = val_edit; all_cnt = 1; }
                    else if (d == all_d && rng.rand_int(++all_cnt) == 0) { ar = r; ac = col_edit; av = val_edit; }
                    if (tabu[((size_t)r * k + col_edit) * v + val_edit] <= uiter || n_miss + d < local_best) {
                        if (d < best_d) { best_d = d; br = r; bc = col_edit; bv = val_edit; best_cnt = 1; }
                        else if (d == best_d && rng.rand_int(++best_cnt) == 0) { br = r; bc = col_edit; bv = val_edit; }
                    }
                }
            };
            scan_list(rows_b, c1, a);
            scan_list(rows_a, c2, b);

            if (best_cnt > 0) {
                apply_move(br, bc, bv, uiter);
            } else if (all_cnt > 0) {
                apply_move(ar, ac, av, uiter);
            } else {
                // Fallback: edit a random row (or unfreeze)
                int r = rng.rand_int(N);
                if (rng.rand_int(2) == 0) apply_move(r, c1, a, uiter);
                else apply_move(r, c2, b, uiter);
            }

            if (n_miss < local_best) {
                local_best = n_miss;
                int prev = global_best.load(std::memory_order_relaxed);
                while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
            }
            iter++;
        }
    }

    best_miss_out = found.load() ? 0 : global_best.load();
    return found.load();
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Modes:\n"
                        "  %s reduce <in.txt> <v> <k> <out_prefix> <step_time_sec> <threads> <stop_N> [seed]\n"
                        "  %s extend <in.txt> <v> <k_in> <add_rows> <out.txt> <time_sec> <threads> [seed]\n",
                argv[0], argv[0]);
        return 1;
    }
    std::string mode = argv[1];

    if (mode == "reduce") {
        std::string in_path = argv[2];
        int v = atoi(argv[3]);
        int k = atoi(argv[4]);
        std::string out_prefix = argv[5];
        double step_sec = atof(argv[6]);
        int threads = atoi(argv[7]);
        int stop_N = atoi(argv[8]);
        uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 424242ULL;

        std::vector<uint8_t> cur;
        int N = 0;
        if (!read_ca(in_path, k, v, cur, N)) {
            fprintf(stderr, "Failed to read %s\n", in_path.c_str());
            return 2;
        }
        if (!verify_t2(cur, N, k, v)) {
            fprintf(stderr, "Input CA is INVALID!\n");
            return 2;
        }
        printf("LOADED VALID CA(%d; 2, %d, %d)\n", N, k, v);
        fflush(stdout);

        while (N > stop_N) {
            auto losses = compute_row_losses(cur, N, k, v);
            std::vector<int> order(N);
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) { return losses[a] < losses[b]; });

            // Build top-4 lowest-loss row-deleted seeds
            int nseeds = std::min(4, N);
            std::vector<std::vector<uint8_t>> seeds;
            for (int si = 0; si < nseeds; ++si) {
                int drop = order[si];
                std::vector<uint8_t> sarr;
                sarr.reserve((N - 1) * k);
                for (int r = 0; r < N; ++r) {
                    if (r == drop) continue;
                    sarr.insert(sarr.end(), cur.begin() + r * k, cur.begin() + (r + 1) * k);
                }
                seeds.push_back(std::move(sarr));
            }
            auto t0 = std::chrono::steady_clock::now();
            std::vector<uint8_t> next_arr;
            int best_miss = 0;
            bool ok = repair_t2_multi(seeds, N - 1, k, v, step_sec, threads, seed + N * 131ULL, next_arr, best_miss);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (!ok) {
                printf("STOPPED at N=%d (tried N=%d min_loss=%d best_miss=%d [%.2fs])\n",
                       N, N - 1, losses[order[0]], best_miss, dt);
                fflush(stdout);
                break;
            }
            if (!verify_t2(next_arr, N - 1, k, v)) {
                fprintf(stderr, "INTERNAL VERIFY FAIL at N=%d!\n", N - 1);
                return 3;
            }
            cur = std::move(next_arr);
            N--;
            std::string fn = out_prefix + "_N" + std::to_string(N) + ".txt";
            write_ca(fn, cur, N, k);
            printf("REDUCED VALID CA(%d; 2, %d, %d) (min_loss=%d) [%.2fs] -> %s\n",
                   N, k, v, losses[order[0]], dt, fn.c_str());
            fflush(stdout);
        }
        return 0;
    } else if (mode == "extend") {
        std::string in_path = argv[2];
        int v = atoi(argv[3]);
        int k_in = atoi(argv[4]);
        int add_rows = atoi(argv[5]);
        std::string out_path = argv[6];
        double time_sec = atof(argv[7]);
        int threads = atoi(argv[8]);
        uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 777777ULL;

        std::vector<uint8_t> in_arr;
        int N_in = 0;
        if (!read_ca(in_path, k_in, v, in_arr, N_in)) {
            fprintf(stderr, "Failed to read %s\n", in_path.c_str());
            return 2;
        }
        int k_new = k_in + 1;
        int N_new = N_in + add_rows;

        // Build 8 greedy-initialized seeds for the new column + new rows!
        std::vector<std::vector<uint8_t>> seeds;
        for (int si = 0; si < 8; ++si) {
            RNG rng(seed + si * 99991ULL);
            std::vector<uint8_t> arr(N_new * k_new, 0);
            for (int r = 0; r < N_in; ++r)
                for (int c = 0; c < k_in; ++c)
                    arr[r * k_new + c] = in_arr[r * k_in + c];
            // Greedily fill new column (k_in) for rows 0..N_in-1
            std::vector<uint8_t> cov(k_in * v * v, 0);
            std::vector<int> rorder(N_in);
            std::iota(rorder.begin(), rorder.end(), 0);
            for (int i = N_in - 1; i > 0; --i) std::swap(rorder[i], rorder[rng.rand_int(i + 1)]);
            for (int r : rorder) {
                int best_g = -1, best_cnt = 0;
                uint8_t best_val = 0;
                for (int val = 0; val < v; ++val) {
                    int gain = 0;
                    for (int c = 0; c < k_in; ++c) {
                        uint8_t a = arr[r * k_new + c];
                        if (!cov[c * v * v + a * v + val]) gain++;
                    }
                    if (gain > best_g) { best_g = gain; best_val = (uint8_t)val; best_cnt = 1; }
                    else if (gain == best_g && rng.rand_int(++best_cnt) == 0) best_val = (uint8_t)val;
                }
                arr[r * k_new + k_in] = best_val;
                for (int c = 0; c < k_in; ++c) cov[c * v * v + arr[r * k_new + c] * v + best_val] = 1;
            }
            // Greedily fill added rows
            for (int r = N_in; r < N_new; ++r) {
                // Pick new col value with most missing pairs
                int best_m = -1, best_cnt = 0; uint8_t best_val = 0;
                for (int val = 0; val < v; ++val) {
                    int m = 0;
                    for (int c = 0; c < k_in; ++c)
                        for (int a = 0; a < v; ++a)
                            if (!cov[c * v * v + a * v + val]) m++;
                    if (m > best_m) { best_m = m; best_val = (uint8_t)val; best_cnt = 1; }
                    else if (m == best_m && rng.rand_int(++best_cnt) == 0) best_val = (uint8_t)val;
                }
                arr[r * k_new + k_in] = best_val;
                for (int c = 0; c < k_in; ++c) {
                    // Pick an uncovered symbol a for (c, best_val)
                    std::vector<uint8_t> uncov;
                    for (int a = 0; a < v; ++a)
                        if (!cov[c * v * v + a * v + best_val]) uncov.push_back((uint8_t)a);
                    uint8_t sym = uncov.empty() ? (uint8_t)rng.rand_int(v) : uncov[rng.rand_int((uint32_t)uncov.size())];
                    arr[r * k_new + c] = sym;
                    cov[c * v * v + sym * v + best_val] = 1;
                }
            }
            seeds.push_back(std::move(arr));
        }

        auto t0 = std::chrono::steady_clock::now();
        std::vector<uint8_t> out_arr;
        int best_miss = 0;
        bool ok = repair_t2_multi(seeds, N_new, k_new, v, time_sec, threads, seed, out_arr, best_miss, k_in, N_in);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (!ok) {
            printf("EXTEND_FAIL CA(%d; 2, %d, %d) (+%d rows) best_miss=%d [%.2fs]\n",
                   N_new, k_new, v, add_rows, best_miss, dt);
            return 1;
        }
        bool vok = verify_t2(out_arr, N_new, k_new, v);
        printf("EXTEND_%s CA(%d; 2, %d, %d) (+%d rows) [%.2fs]\n",
               vok ? "OK" : "INVALID", N_new, k_new, v, add_rows, dt);
        if (vok) write_ca(out_path, out_arr, N_new, k_new);
        return vok ? 0 : 3;
    }
    return 1;
}
