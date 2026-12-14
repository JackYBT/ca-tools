// t3_opt.cpp: Ultra-fast 16-thread t=3 covering array optimizer
//   - reduce: iterative minimum-unique-loss row deletion + missing-tuple-guided tabu repair
//   - extend: column extension (k -> k+1) with +add_rows + missing-tuple-guided tabu repair
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 t3_opt.cpp -o t3_opt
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
        uint64_t x = s; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; s = x;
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
        std::string tok;
        std::vector<int> row;
        while (iss >> tok) {
            if (tok.size() > 1 && row.empty() && v <= 10 && (int)tok.size() == k &&
                tok.find_first_not_of("0123456789*") == std::string::npos) {
                for (char ch : tok) row.push_back(ch == '*' ? 0 : (ch - '0'));
                break;
            }
            row.push_back(tok == "*" ? 0 : std::stoi(tok));
        }
        if ((int)row.size() != k) return false;
        for (int x : row) {
            if (x < 0 || x >= v) return false;
            arr.push_back((uint8_t)x);
        }
        N++;
    }
    return N > 0;
}

void write_ca(const std::string& path, const std::vector<uint8_t>& arr, int N, int k) {
    std::ofstream f(path);
    for (int r = 0; r < N; ++r) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << (int)arr[r * k + c]; }
        f << '\n';
    }
}

bool verify_t3(const std::vector<uint8_t>& arr, int N, int k, int v) {
    int v2 = v * v, v3 = v2 * v;
    std::vector<uint8_t> seen(v3);
    for (int c1 = 0; c1 < k; ++c1)
        for (int c2 = c1 + 1; c2 < k; ++c2)
            for (int c3 = c2 + 1; c3 < k; ++c3) {
                std::fill(seen.begin(), seen.end(), 0);
                int cnt = 0;
                for (int r = 0; r < N; ++r) {
                    int idx = arr[r * k + c1] * v2 + arr[r * k + c2] * v + arr[r * k + c3];
                    if (!seen[idx]) { seen[idx] = 1; cnt++; }
                }
                if (cnt != v3) return false;
            }
    return true;
}

std::vector<int> compute_row_losses_t3(const std::vector<uint8_t>& arr, int N, int k, int v) {
    int v2 = v * v, v3 = v2 * v;
    std::vector<int> loss(N, 0);
    std::vector<uint16_t> cnt(v3);
    std::vector<int> who(v3);
    for (int c1 = 0; c1 < k; ++c1)
        for (int c2 = c1 + 1; c2 < k; ++c2)
            for (int c3 = c2 + 1; c3 < k; ++c3) {
                std::fill(cnt.begin(), cnt.end(), 0);
                for (int r = 0; r < N; ++r) {
                    int idx = arr[r * k + c1] * v2 + arr[r * k + c2] * v + arr[r * k + c3];
                    cnt[idx]++; who[idx] = r;
                }
                for (int idx = 0; idx < v3; ++idx) if (cnt[idx] == 1) loss[who[idx]]++;
            }
    return loss;
}

struct AdjPair { uint8_t c2, c3; uint8_t pos; int tid; };
// pos = 0 if c < c2 < c3 (mult v^2), 1 if c2 < c < c3 (mult v), 2 if c2 < c3 < c (mult 1)

bool repair_t3_multi(const std::vector<std::vector<uint8_t>>& seeds, int N, int k, int v,
                     double time_sec, int threads, uint64_t base_seed,
                     std::vector<uint8_t>& out_arr, int& best_miss_out,
                     int focus_col = -1, int focus_rows_from = -1) {
    int v2 = v * v, v3 = v2 * v;
    // Build canonical triple table: c1 < c2 < c3
    struct Tri3 { uint8_t c1, c2, c3; };
    std::vector<Tri3> tris;
    std::vector<std::vector<AdjPair>> adj(k);
    for (int c1 = 0; c1 < k; ++c1)
        for (int c2 = c1 + 1; c2 < k; ++c2)
            for (int c3 = c2 + 1; c3 < k; ++c3) {
                int tid = (int)tris.size();
                tris.push_back({(uint8_t)c1, (uint8_t)c2, (uint8_t)c3});
                adj[c1].push_back({(uint8_t)c2, (uint8_t)c3, 0, tid});
                adj[c2].push_back({(uint8_t)c1, (uint8_t)c3, 1, tid});
                adj[c3].push_back({(uint8_t)c1, (uint8_t)c2, 2, tid});
            }
    int nT = (int)tris.size();
    int mult_tbl[3][3] = {
        {v2, v, 1}, // pos 0: (c, c2, c3) -> c*v2 + c2*v + c3
        {v, v2, 1}, // pos 1: (c2, c, c3) -> c2*v2 + c*v + c3
        {1, v2, v}  // pos 2: (c2, c3, c) -> c2*v2 + c3*v + c
    };

    std::atomic<bool> found(false);
    std::atomic<int> global_best(1000000000);
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid_th = omp_get_thread_num();
        RNG rng(base_seed + (uint64_t)tid_th * 1000003ULL + 29ULL);
        std::vector<uint8_t> A = seeds[tid_th % seeds.size()];

        double p_rw = 0.004 + 0.005 * (tid_th % 8);
        int tenure_base = 3 + (tid_th % 5) * 3;
        int tenure_span = 5 + (tid_th % 4) * 4;
        int unfreeze_iter = (focus_col >= 0 && (tid_th % 2 == 1)) ? (1500 + (tid_th % 4) * 2000) : 0;

        if (tid_th >= (int)seeds.size() && (tid_th % 3 == 2)) {
            for (int p = 0; p < 4 + (tid_th % 4); ++p) {
                A[rng.rand_int(N) * k + rng.rand_int(k)] = (uint8_t)rng.rand_int(v);
            }
        }

        std::vector<uint16_t> cnt((size_t)nT * v3, 0);
        for (int ti = 0; ti < nT; ++ti) {
            int c1 = tris[ti].c1, c2 = tris[ti].c2, c3 = tris[ti].c3;
            uint16_t* ct = &cnt[(size_t)ti * v3];
            for (int r = 0; r < N; ++r) {
                const uint8_t* row = &A[r * k];
                ct[row[c1] * v2 + row[c2] * v + row[c3]]++;
            }
        }

        std::vector<int> miss_pos((size_t)nT * v3, -1);
        std::vector<uint32_t> miss_list;
        miss_list.reserve(65536);
        for (int ti = 0; ti < nT; ++ti) {
            const uint16_t* ct = &cnt[(size_t)ti * v3];
            for (int code = 0; code < v3; ++code) {
                if (ct[code] == 0) {
                    size_t idx = (size_t)ti * v3 + code;
                    miss_pos[idx] = (int)miss_list.size();
                    miss_list.push_back((uint32_t)idx);
                }
            }
        }
        int n_miss = (int)miss_list.size();
        int local_best = n_miss;
        {
            int prev = global_best.load(std::memory_order_relaxed);
            while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
        }

        std::vector<std::vector<int>> col_val_rows(k * v);
        std::vector<int> pos_in_cvr(N * k);
        for (int r = 0; r < N; ++r)
            for (int c = 0; c < k; ++c) {
                int cv = c * v + A[r * k + c];
                pos_in_cvr[r * k + c] = (int)col_val_rows[cv].size();
                col_val_rows[cv].push_back(r);
            }
        std::vector<uint32_t> tabu((size_t)N * k * v, 0);

        auto add_m = [&](size_t idx) {
            miss_pos[idx] = (int)miss_list.size();
            miss_list.push_back((uint32_t)idx);
        };
        auto rem_m = [&](size_t idx) {
            int p = miss_pos[idx];
            uint32_t last = miss_list.back();
            miss_list[p] = last;
            miss_pos[last] = p;
            miss_list.pop_back();
            miss_pos[idx] = -1;
        };

        auto eval_move = [&](int r, int c, uint8_t nv) -> int {
            uint8_t ov = A[r * k + c];
            if (nv == ov) return 1000000;
            int delta = 0;
            const uint8_t* row = &A[r * k];
            for (const auto& ap : adj[c]) {
                const int* mt = mult_tbl[ap.pos];
                int base = row[ap.c2] * mt[1] + row[ap.c3] * mt[2];
                const uint16_t* ct = &cnt[(size_t)ap.tid * v3];
                if (ct[base + ov * mt[0]] == 1) delta++;
                if (ct[base + nv * mt[0]] == 0) delta--;
            }
            return delta;
        };

        auto apply_move = [&](int r, int c, uint8_t nv, uint32_t iter) {
            uint8_t ov = A[r * k + c];
            if (ov == nv) return;
            {
                auto& vo = col_val_rows[c * v + ov];
                int idx = pos_in_cvr[r * k + c];
                int lr = vo.back(); vo[idx] = lr; pos_in_cvr[lr * k + c] = idx; vo.pop_back();
                auto& vn = col_val_rows[c * v + nv];
                pos_in_cvr[r * k + c] = (int)vn.size(); vn.push_back(r);
            }
            A[r * k + c] = nv;
            int ten = tenure_base + std::min(35, n_miss / 3) + (int)rng.rand_int(tenure_span);
            tabu[((size_t)r * k + c) * v + ov] = iter + (uint32_t)ten;

            const uint8_t* row = &A[r * k];
            for (const auto& ap : adj[c]) {
                const int* mt = mult_tbl[ap.pos];
                int base = row[ap.c2] * mt[1] + row[ap.c3] * mt[2];
                size_t toff = (size_t)ap.tid * v3;
                size_t oidx = toff + base + ov * mt[0];
                size_t nidx = toff + base + nv * mt[0];
                if (--cnt[oidx] == 0) add_m(oidx);
                if (cnt[nidx]++ == 0) rem_m(nidx);
            }
            n_miss = (int)miss_list.size();
        };

        struct Cand { int r, c; uint8_t val; };
        std::vector<Cand> cands; cands.reserve(256);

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
            if ((iter & 1023) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
            }

            uint32_t midx = miss_list[rng.rand_int((uint32_t)n_miss)];
            int ti = (int)(midx / v3);
            int code = (int)(midx % v3);
            int c1 = tris[ti].c1, c2 = tris[ti].c2, c3 = tris[ti].c3;
            uint8_t a = (uint8_t)(code / v2);
            uint8_t b = (uint8_t)((code / v) % v);
            uint8_t d = (uint8_t)(code % v);
            bool frozen = (iter < unfreeze_iter);

            cands.clear();
            // Side 1: A[r][c2]==b && A[r][c3]==d -> set c1 = a
            if (!frozen || c1 == focus_col || focus_rows_from >= 0) {
                for (int r : col_val_rows[c2 * v + b]) {
                    if (A[r * k + c3] == d && A[r * k + c1] != a) {
                        if (!frozen || c1 == focus_col || (focus_rows_from >= 0 && r >= focus_rows_from))
                            cands.push_back({r, c1, a});
                    }
                }
            }
            // Side 2: A[r][c1]==a && A[r][c3]==d -> set c2 = b
            if (!frozen || c2 == focus_col || focus_rows_from >= 0) {
                for (int r : col_val_rows[c1 * v + a]) {
                    if (A[r * k + c3] == d && A[r * k + c2] != b) {
                        if (!frozen || c2 == focus_col || (focus_rows_from >= 0 && r >= focus_rows_from))
                            cands.push_back({r, c2, b});
                    }
                }
            }
            // Side 3: A[r][c1]==a && A[r][c2]==b -> set c3 = d
            if (!frozen || c3 == focus_col || focus_rows_from >= 0) {
                for (int r : col_val_rows[c1 * v + a]) {
                    if (A[r * k + c2] == b && A[r * k + c3] != d) {
                        if (!frozen || c3 == focus_col || (focus_rows_from >= 0 && r >= focus_rows_from))
                            cands.push_back({r, c3, d});
                    }
                }
            }

            uint32_t uiter = (uint32_t)iter;
            if (cands.empty()) {
                // Rare: pick a row matching 1 of the 3 values and set a second one!
                int r = rng.rand_int(N);
                int which = rng.rand_int(3);
                if (which == 0) apply_move(r, c1, a, uiter);
                else if (which == 1) apply_move(r, c2, b, uiter);
                else apply_move(r, c3, d, uiter);
                iter++;
                continue;
            }
            if (rng.rand_double() < p_rw) {
                auto cm = cands[rng.rand_int((uint32_t)cands.size())];
                apply_move(cm.r, cm.c, cm.val, uiter);
                iter++;
                continue;
            }

            int best_d = 1000000, best_cnt = 0; Cand bm = cands[0];
            int all_d = 1000000, all_cnt = 0; Cand am = cands[0];
            for (const auto& cm : cands) {
                int dm = eval_move(cm.r, cm.c, cm.val);
                if (dm >= 1000000) continue;
                if (dm < all_d) { all_d = dm; am = cm; all_cnt = 1; }
                else if (dm == all_d && rng.rand_int(++all_cnt) == 0) am = cm;
                if (tabu[((size_t)cm.r * k + cm.c) * v + cm.val] <= uiter || n_miss + dm < local_best) {
                    if (dm < best_d) { best_d = dm; bm = cm; best_cnt = 1; }
                    else if (dm == best_d && rng.rand_int(++best_cnt) == 0) bm = cm;
                }
            }
            Cand ch = (best_cnt > 0) ? bm : am;
            apply_move(ch.r, ch.c, ch.val, uiter);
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
        fprintf(stderr, "Usage:\n"
                        "  %s reduce <in.txt> <v> <k> <out_prefix> <step_sec> <threads> <stop_N> [seed]\n"
                        "  %s extend <in.txt> <v> <k_in> <add_rows> <out.txt> <time_sec> <threads> [seed]\n",
                argv[0], argv[0]);
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "reduce") {
        std::string in_path = argv[2];
        int v = atoi(argv[3]), k = atoi(argv[4]);
        std::string out_prefix = argv[5];
        double step_sec = atof(argv[6]);
        int threads = atoi(argv[7]), stop_N = atoi(argv[8]);
        uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 314159ULL;

        std::vector<uint8_t> cur; int N = 0;
        if (!read_ca(in_path, k, v, cur, N) || !verify_t3(cur, N, k, v)) {
            fprintf(stderr, "Invalid input %s\n", in_path.c_str()); return 2;
        }
        printf("LOADED VALID CA(%d; 3, %d, %d)\n", N, k, v); fflush(stdout);
        while (N > stop_N) {
            auto losses = compute_row_losses_t3(cur, N, k, v);
            std::vector<int> order(N); std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) { return losses[a] < losses[b]; });
            std::vector<std::vector<uint8_t>> seeds;
            for (int si = 0; si < std::min(4, N); ++si) {
                int drop = order[si];
                std::vector<uint8_t> sarr; sarr.reserve((N - 1) * k);
                for (int r = 0; r < N; ++r) if (r != drop) sarr.insert(sarr.end(), cur.begin() + r * k, cur.begin() + (r + 1) * k);
                seeds.push_back(std::move(sarr));
            }
            auto t0 = std::chrono::steady_clock::now();
            std::vector<uint8_t> nxt; int bm = 0;
            bool ok = repair_t3_multi(seeds, N - 1, k, v, step_sec, threads, seed + N * 131ULL, nxt, bm);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (!ok) {
                printf("STOPPED at N=%d (tried N=%d min_loss=%d best_miss=%d [%.2fs])\n", N, N - 1, losses[order[0]], bm, dt);
                fflush(stdout); break;
            }
            if (!verify_t3(nxt, N - 1, k, v)) { fprintf(stderr, "VERIFY FAIL!\n"); return 3; }
            cur = std::move(nxt); N--;
            std::string fn = out_prefix + "_N" + std::to_string(N) + ".txt";
            write_ca(fn, cur, N, k);
            printf("REDUCED VALID CA(%d; 3, %d, %d) (min_loss=%d) [%.2fs] -> %s\n", N, k, v, losses[order[0]], dt, fn.c_str());
            fflush(stdout);
        }
        return 0;
    } else if (mode == "extend") {
        std::string in_path = argv[2];
        int v = atoi(argv[3]), k_in = atoi(argv[4]), add_rows = atoi(argv[5]);
        std::string out_path = argv[6];
        double time_sec = atof(argv[7]);
        int threads = atoi(argv[8]);
        uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 271828ULL;

        std::vector<uint8_t> in_arr; int N_in = 0;
        if (!read_ca(in_path, k_in, v, in_arr, N_in)) { fprintf(stderr, "Read fail\n"); return 2; }
        int k_new = k_in + 1, N_new = N_in + add_rows;
        int v2 = v * v, v3 = v2 * v;
        int npairs = k_in * (k_in - 1) / 2;
        std::vector<std::pair<int, int>> pairs;
        for (int c1 = 0; c1 < k_in; ++c1)
            for (int c2 = c1 + 1; c2 < k_in; ++c2) pairs.push_back({c1, c2});

        // Build 16 IPOG-F greedy-initialized seeds (horizontal + greedy vertical row packing)!
        std::vector<std::vector<uint8_t>> seeds;
        for (int si = 0; si < 16; ++si) {
            RNG rng(seed + si * 99991ULL);
            std::vector<uint8_t> arr(N_new * k_new, 0);
            for (int r = 0; r < N_in; ++r)
                for (int c = 0; c < k_in; ++c) arr[r * k_new + c] = in_arr[r * k_in + c];
            std::vector<uint8_t> cov((size_t)npairs * v3, 0);
            // Map (c1, c2) -> pi
            std::vector<int> pair_idx(k_in * k_in, -1);
            for (int pi = 0; pi < npairs; ++pi) {
                pair_idx[pairs[pi].first * k_in + pairs[pi].second] = pi;
                pair_idx[pairs[pi].second * k_in + pairs[pi].first] = pi;
            }
            // Horizontal greedy on existing N_in rows
            std::vector<int> rorder(N_in); std::iota(rorder.begin(), rorder.end(), 0);
            for (int i = N_in - 1; i > 0; --i) std::swap(rorder[i], rorder[rng.rand_int(i + 1)]);
            for (int r : rorder) {
                int best_g = -1, best_cnt = 0; uint8_t best_val = 0;
                for (int val = 0; val < v; ++val) {
                    int gain = 0;
                    for (int pi = 0; pi < npairs; ++pi) {
                        uint8_t a = arr[r * k_new + pairs[pi].first];
                        uint8_t b = arr[r * k_new + pairs[pi].second];
                        if (!cov[(size_t)pi * v3 + a * v2 + b * v + val]) gain++;
                    }
                    if (gain > best_g) { best_g = gain; best_val = (uint8_t)val; best_cnt = 1; }
                    else if (gain == best_g && rng.rand_int(++best_cnt) == 0) best_val = (uint8_t)val;
                }
                arr[r * k_new + k_in] = best_val;
                for (int pi = 0; pi < npairs; ++pi) {
                    uint8_t a = arr[r * k_new + pairs[pi].first];
                    uint8_t b = arr[r * k_new + pairs[pi].second];
                    cov[(size_t)pi * v3 + a * v2 + b * v + best_val] = 1;
                }
            }
            // Build list of still-missing new-column triples for vertical greedy packing!
            std::vector<int> pair_rem(npairs, 0);
            std::vector<std::vector<int>> pair_miss(npairs);
            for (int pi = 0; pi < npairs; ++pi) {
                const uint8_t* cp = &cov[(size_t)pi * v3];
                for (int code = 0; code < v3; ++code) {
                    if (!cp[code]) pair_miss[pi].push_back(code);
                }
                pair_rem[pi] = (int)pair_miss[pi].size();
            }
            // Vertical IPOG-F greedy for new rows r = N_in .. N_new - 1
            std::vector<int> corder(k_in);
            std::vector<uint8_t> set_flag(k_in);
            std::vector<int> set_cols; set_cols.reserve(k_in);
            for (int r = N_in; r < N_new; ++r) {
                // Find pair with max remaining uncovered triples (random tie-break)
                int best_pi = -1, max_rem = 0, tie = 0;
                for (int pi = 0; pi < npairs; ++pi) {
                    if (pair_rem[pi] > max_rem) { max_rem = pair_rem[pi]; best_pi = pi; tie = 1; }
                    else if (pair_rem[pi] == max_rem && max_rem > 0 && rng.rand_int(++tie) == 0) best_pi = pi;
                }
                if (best_pi < 0) {
                    for (int c = 0; c < k_new; ++c) arr[r * k_new + c] = (uint8_t)rng.rand_int(v);
                    continue;
                }
                // Pick a random still-uncovered triple from pair_miss[best_pi]
                int chosen_code = -1;
                auto& pm = pair_miss[best_pi];
                while (!pm.empty()) {
                    int idx = rng.rand_int((uint32_t)pm.size());
                    int code = pm[idx];
                    pm[idx] = pm.back(); pm.pop_back();
                    if (!cov[(size_t)best_pi * v3 + code]) { chosen_code = code; break; }
                }
                if (chosen_code < 0) {
                    pair_rem[best_pi] = 0;
                    for (int c = 0; c < k_new; ++c) arr[r * k_new + c] = (uint8_t)rng.rand_int(v);
                    continue;
                }
                int sc1 = pairs[best_pi].first, sc2 = pairs[best_pi].second;
                uint8_t sa = (uint8_t)(chosen_code / v2);
                uint8_t sb = (uint8_t)((chosen_code / v) % v);
                uint8_t sd = (uint8_t)(chosen_code % v);
                arr[r * k_new + sc1] = sa;
                arr[r * k_new + sc2] = sb;
                arr[r * k_new + k_in] = sd;
                std::fill(set_flag.begin(), set_flag.end(), 0);
                set_flag[sc1] = 1; set_flag[sc2] = 1;
                set_cols.clear(); set_cols.push_back(sc1); set_cols.push_back(sc2);
                std::iota(corder.begin(), corder.end(), 0);
                for (int i = k_in - 1; i > 0; --i) std::swap(corder[i], corder[rng.rand_int(i + 1)]);
                for (int c : corder) {
                    if (set_flag[c]) continue;
                    int bg = -1, bc = 0; uint8_t bv = 0;
                    for (int val = 0; val < v; ++val) {
                        int g = 0;
                        for (int oc : set_cols) {
                            int pi = pair_idx[c * k_in + oc];
                            int c1 = pairs[pi].first;
                            uint8_t a = (c == c1) ? (uint8_t)val : arr[r * k_new + oc];
                            uint8_t b = (c == c1) ? arr[r * k_new + oc] : (uint8_t)val;
                            if (!cov[(size_t)pi * v3 + a * v2 + b * v + sd]) g++;
                        }
                        if (g > bg) { bg = g; bv = (uint8_t)val; bc = 1; }
                        else if (g == bg && rng.rand_int(++bc) == 0) bv = (uint8_t)val;
                    }
                    arr[r * k_new + c] = bv;
                    set_flag[c] = 1;
                    set_cols.push_back(c);
                }
                // Mark covered triples for this new row
                uint8_t sd_val = arr[r * k_new + k_in];
                for (int pi = 0; pi < npairs; ++pi) {
                    uint8_t a = arr[r * k_new + pairs[pi].first];
                    uint8_t b = arr[r * k_new + pairs[pi].second];
                    size_t idx = (size_t)pi * v3 + a * v2 + b * v + sd_val;
                    if (!cov[idx]) { cov[idx] = 1; pair_rem[pi]--; }
                }
            }
            seeds.push_back(std::move(arr));
        }

        auto t0 = std::chrono::steady_clock::now();
        std::vector<uint8_t> out_arr; int bm = 0;
        bool ok = repair_t3_multi(seeds, N_new, k_new, v, time_sec, threads, seed, out_arr, bm, k_in, N_in);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (!ok) {
            printf("EXTEND_FAIL CA(%d; 3, %d, %d) (+%d rows) best_miss=%d [%.2fs]\n", N_new, k_new, v, add_rows, bm, dt);
            return 1;
        }
        bool vok = verify_t3(out_arr, N_new, k_new, v);
        printf("EXTEND_%s CA(%d; 3, %d, %d) (+%d rows) [%.2fs]\n", vok ? "OK" : "INVALID", N_new, k_new, v, add_rows, dt);
        if (vok) write_ca(out_path, out_arr, N_new, k_new);
        return vok ? 0 : 3;
    }
    return 1;
}
