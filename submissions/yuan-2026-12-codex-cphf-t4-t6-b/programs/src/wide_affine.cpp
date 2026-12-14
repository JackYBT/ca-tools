// cphf_aff_tabu.cpp:
//   Unified 16-thread non-cyclic AFFINE CPHF(n; k, q, t) staircase solver for t in {3,4,5,6},
//   yielding CA(n*(q^t - q) + q; t, k, q)!
//   Uses hyperplane-normal acceleration + missing-tset-guided tabu search, extending k -> k+1 -> ...
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 cphf_aff_tabu.cpp -o cphf_aff_tabu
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

struct Hyperplane {
    uint8_t h[6];
    uint8_t rhs;
    uint8_t dead; // 1 if the t-1 points are already affinely dependent
};

struct AG {
    GF gf;
    int t, dim, q, P;
    std::vector<std::array<uint8_t, 6>> pts;

    void init(int t_, int q_) {
        t = t_; dim = t - 1; q = q_;
        gf.init(q);
        P = 1; for (int i = 0; i < dim; ++i) P *= q;
        pts.resize(P);
        for (int i = 0; i < P; ++i) {
            int x = i;
            for (int d = 0; d < dim; ++d) { pts[i][d] = (uint8_t)(x % q); x /= q; }
            for (int d = dim; d < 6; ++d) pts[i][d] = 0;
        }
    }

    // Compute hyperplane normal h orthogonal to p[1]-p[0], ..., p[t-2]-p[0], and rhs = dot(h, p[0])
    inline Hyperplane hyperplane(const int* p) const {
        Hyperplane hp;
        hp.dead = 0;
        for (int i = 0; i < 6; ++i) hp.h[i] = 0;
        int R = dim - 1; // t - 2 rows, dim columns
        uint8_t M[5][5];
        const auto& p0 = pts[p[0]];
        for (int r = 0; r < R; ++r) {
            const auto& pr = pts[p[r + 1]];
            for (int c = 0; c < dim; ++c) M[r][c] = gf.sub[pr[c]][p0[c]];
        }
        int piv_col[5];
        int pr_row = 0;
        for (int c = 0; c < dim && pr_row < R; ++c) {
            int found = -1;
            for (int r = pr_row; r < R; ++r) if (M[r][c]) { found = r; break; }
            if (found < 0) continue;
            if (found != pr_row) for (int j = c; j < dim; ++j) std::swap(M[found][j], M[pr_row][j]);
            uint8_t iv = gf.inv[M[pr_row][c]];
            for (int j = c; j < dim; ++j) M[pr_row][j] = gf.mul[M[pr_row][j]][iv];
            for (int r = 0; r < R; ++r) {
                if (r == pr_row || !M[r][c]) continue;
                uint8_t f = M[r][c];
                for (int j = c; j < dim; ++j) M[r][j] = gf.sub[M[r][j]][gf.mul[f][M[pr_row][j]]];
            }
            piv_col[pr_row++] = c;
        }
        if (pr_row < R) { hp.dead = 1; hp.rhs = 0; return hp; }
        // Find the unique free column
        bool is_piv[5] = {false, false, false, false, false};
        for (int r = 0; r < R; ++r) is_piv[piv_col[r]] = true;
        int fc = -1;
        for (int c = 0; c < dim; ++c) if (!is_piv[c]) { fc = c; break; }
        if (fc < 0) { hp.dead = 1; hp.rhs = 0; return hp; }
        hp.h[fc] = 1;
        for (int r = 0; r < R; ++r) hp.h[piv_col[r]] = gf.sub[0][M[r][fc]];
        uint8_t rhs = 0;
        for (int c = 0; c < dim; ++c) rhs = gf.add[rhs][gf.mul[hp.h[c]][p0[c]]];
        hp.rhs = rhs;
        return hp;
    }

    inline bool covers_hp(const Hyperplane& hp, int pt_id) const {
        if (hp.dead) return false;
        const auto& pt = pts[pt_id];
        uint8_t s = 0;
        for (int c = 0; c < dim; ++c) s = gf.add[s][gf.mul[hp.h[c]][pt[c]]];
        return s != hp.rhs;
    }

    inline bool covers(const int* p) const {
        Hyperplane hp = hyperplane(p);
        return covers_hp(hp, p[t - 1]);
    }
};

struct TSet { uint8_t c[6]; };

void gen_tsets(int k, int t, std::vector<TSet>& out) {
    out.clear();
    uint8_t cur[6];
    auto rec = [&](auto&& self, int start, int depth) -> void {
        if (depth == t) {
            TSet ts; for (int i = 0; i < t; ++i) ts.c[i] = cur[i];
            out.push_back(ts);
            return;
        }
        for (int c = start; c <= k - (t - depth); ++c) {
            cur[depth] = (uint8_t)c;
            self(self, c + 1, depth + 1);
        }
    };
    rec(rec, 0, 0);
}

bool repair_cphf(const AG& ag, int nrows, int k, const std::vector<std::vector<int>>& init_M,
                 double time_sec, int threads, uint64_t base_seed,
                 std::vector<std::vector<int>>& out_M, int& best_miss_out) {
    int t = ag.t, P = ag.P;
    std::vector<TSet> tsets;
    gen_tsets(k, t, tsets);
    int nT = (int)tsets.size();
    std::vector<std::vector<int>> col_tsets(k);
    for (int ti = 0; ti < nT; ++ti)
        for (int j = 0; j < t; ++j) col_tsets[tsets[ti].c[j]].push_back(ti);

    std::atomic<bool> found(false);
    std::atomic<int> global_best(1000000000);
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        RNG rng(base_seed + (uint64_t)tid * 1000003ULL + 37ULL);
        std::vector<std::vector<int>> M = init_M;
        if (tid > 0) {
            // Slight random perturbation on extra threads (and fresh random last col on half)
            if (tid % 2 == 1) {
                for (int r = 0; r < nrows; ++r) M[r][k - 1] = (int)rng.rand_int(P);
            } else {
                for (int p = 0; p < 2 + (tid % 4); ++p)
                    M[rng.rand_int(nrows)][rng.rand_int(k)] = (int)rng.rand_int(P);
            }
        }

        std::vector<uint8_t> row_cov((size_t)nrows * nT, 0);
        std::vector<uint8_t> tot_cov(nT, 0);
        std::vector<int> miss_pos(nT, -1);
        std::vector<int> miss_list; miss_list.reserve(nT);
        std::vector<uint32_t> tabu((size_t)nrows * k * P, 0);

        auto add_m = [&](int ti) { miss_pos[ti] = (int)miss_list.size(); miss_list.push_back(ti); };
        auto rem_m = [&](int ti) {
            int p = miss_pos[ti]; int last = miss_list.back();
            miss_list[p] = last; miss_pos[last] = p; miss_list.pop_back(); miss_pos[ti] = -1;
        };

        int pts_buf[6];
        for (int r = 0; r < nrows; ++r) {
            uint8_t* rc = &row_cov[(size_t)r * nT];
            for (int ti = 0; ti < nT; ++ti) {
                for (int j = 0; j < t; ++j) pts_buf[j] = M[r][tsets[ti].c[j]];
                uint8_t c = ag.covers(pts_buf) ? 1 : 0;
                rc[ti] = c; tot_cov[ti] += c;
            }
        }
        for (int ti = 0; ti < nT; ++ti) if (tot_cov[ti] == 0) add_m(ti);
        int n_miss = (int)miss_list.size();
        int local_best = n_miss;
        {
            int prev = global_best.load(std::memory_order_relaxed);
            while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
        }

        double p_rw = 0.005 + 0.006 * (tid % 6);
        int ten_base = 4 + (tid % 5) * 3;
        int ten_span = 6 + (tid % 4) * 4;
        bool use_paws = (tid % 2 == 0);
        std::vector<int> wt(nT, 1);
        std::vector<int> bumped; bumped.reserve(4096);
        int bump_cnt = 0;
        std::vector<int> crit_ti; crit_ti.reserve(2048);
        std::vector<Hyperplane> crit_hp; crit_hp.reserve(2048);
        std::vector<int> crit_wt; crit_wt.reserve(2048);
        int cand_step = (P <= 256) ? 1 : ((P + 255) / 256);

        long long iter = 0;
        while (!found.load(std::memory_order_relaxed)) {
            if (n_miss == 0) {
                bool exp = false;
                if (found.compare_exchange_strong(exp, true)) {
                    #pragma omp critical
                    { out_M = M; }
                }
                break;
            }
            if ((iter & 255) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
            }

            int pick_ti = miss_list[rng.rand_int((uint32_t)n_miss)];
            const auto& ts = tsets[pick_ti];

            int best_delta = 1000000000, best_r = -1, best_c = -1, best_v = -1, best_cnt = 0;
            int all_delta = 1000000000, all_r = -1, all_c = -1, all_v = -1, all_cnt = 0;
            uint32_t uiter = (uint32_t)iter;

            bool rw = (rng.rand_double() < p_rw);
            if (rw) {
                best_r = (int)rng.rand_int(nrows);
                best_c = ts.c[rng.rand_int(t)];
                best_v = (int)rng.rand_int(P);
            } else {
                for (int j = 0; j < t; ++j) {
                    int col = ts.c[j];
                    for (int r = 0; r < nrows; ++r) {
                        uint8_t* rc = &row_cov[(size_t)r * nT];
                        int old_v = M[r][col];
                        crit_ti.clear(); crit_hp.clear(); crit_wt.clear();
                        int cur_uncov = 0, cur_raw = 0;
                        for (int ti : col_tsets[col]) {
                            if (tot_cov[ti] == rc[ti]) {
                                int w = use_paws ? wt[ti] : 1;
                                crit_ti.push_back(ti);
                                crit_wt.push_back(w);
                                if (rc[ti] == 0) { cur_uncov += w; cur_raw++; }
                                int o_idx = 0;
                                for (int jj = 0; jj < t; ++jj) {
                                    int cc = tsets[ti].c[jj];
                                    if (cc != col) pts_buf[o_idx++] = M[r][cc];
                                }
                                crit_hp.push_back(ag.hyperplane(pts_buf));
                            }
                        }
                        int nC = (int)crit_ti.size();
                        int step_cur = (n_miss <= 4) ? 1 : cand_step;
                        int off = (step_cur > 1) ? (int)rng.rand_int(step_cur) : 0;
                        for (int cand = off; cand < P; cand += step_cur) {
                            if (cand == old_v) continue;
                            int new_uncov = 0, new_raw = 0;
                            for (int ci = 0; ci < nC; ++ci) {
                                if (!ag.covers_hp(crit_hp[ci], cand)) {
                                    new_uncov += crit_wt[ci];
                                    new_raw++;
                                    if (new_uncov - cur_uncov > std::max(best_delta, all_delta)) break;
                                }
                            }
                            int delta = new_uncov - cur_uncov;
                            int rdelta = new_raw - cur_raw;
                            if (n_miss + rdelta == 0) {
                                best_delta = -1000000000; best_r = r; best_c = col; best_v = cand; best_cnt = 1;
                                break;
                            }
                            if (delta < all_delta) { all_delta = delta; all_r = r; all_c = col; all_v = cand; all_cnt = 1; }
                            else if (delta == all_delta && rng.rand_int(++all_cnt) == 0) { all_r = r; all_c = col; all_v = cand; }
                            if (tabu[((size_t)r * k + col) * P + cand] <= uiter || n_miss + rdelta < local_best) {
                                if (delta < best_delta) { best_delta = delta; best_r = r; best_c = col; best_v = cand; best_cnt = 1; }
                                else if (delta == best_delta && rng.rand_int(++best_cnt) == 0) { best_r = r; best_c = col; best_v = cand; }
                            }
                        }
                        if (best_delta == -1000000000) break;
                    }
                    if (best_delta == -1000000000) break;
                }
                if (best_cnt == 0) { best_r = all_r; best_c = all_c; best_v = all_v; best_delta = all_delta; }
                // PAWS dynamic clause weight update at local minima!
                if (use_paws && best_delta >= 0) {
                    for (int mti : miss_list) {
                        if (wt[mti] == 1) bumped.push_back(mti);
                        wt[mti]++;
                    }
                    if (++bump_cnt >= 8 + (tid % 5) * 4) {
                        bump_cnt = 0;
                        size_t j = 0;
                        for (size_t i = 0; i < bumped.size(); ++i) {
                            int bti = bumped[i];
                            if (--wt[bti] > 1) bumped[j++] = bti;
                        }
                        bumped.resize(j);
                    }
                }
            }

            if (best_r >= 0 && M[best_r][best_c] != best_v) {
                int old_v = M[best_r][best_c];
                int ten = ten_base + std::min(25, n_miss / 2) + (int)rng.rand_int(ten_span);
                tabu[((size_t)best_r * k + best_c) * P + old_v] = uiter + (uint32_t)ten;
                M[best_r][best_c] = best_v;
                uint8_t* rc = &row_cov[(size_t)best_r * nT];
                for (int ti : col_tsets[best_c]) {
                    for (int jj = 0; jj < t; ++jj) pts_buf[jj] = M[best_r][tsets[ti].c[jj]];
                    uint8_t nc = ag.covers(pts_buf) ? 1 : 0;
                    if (nc != rc[ti]) {
                        uint8_t old_tot = tot_cov[ti];
                        uint8_t new_tot = (uint8_t)(old_tot - rc[ti] + nc);
                        rc[ti] = nc; tot_cov[ti] = new_tot;
                        if (old_tot == 0 && new_tot > 0) rem_m(ti);
                        else if (old_tot > 0 && new_tot == 0) add_m(ti);
                    }
                }
                n_miss = (int)miss_list.size();
                if (n_miss < local_best) {
                    local_best = n_miss;
                    int prev = global_best.load(std::memory_order_relaxed);
                    while (local_best < prev && !global_best.compare_exchange_weak(prev, local_best)) {}
                }
            }
            iter++;
        }
    }
    best_miss_out = found.load() ? 0 : global_best.load();
    return found.load();
}

void write_affine_ca(const std::string& path, const AG& ag, const std::vector<std::vector<int>>& M, int nrows, int k) {
    int q = ag.q, dim = ag.dim;
    std::ofstream f(path);
    // q constant rows
    for (int x0 = 0; x0 < q; ++x0) {
        for (int c = 0; c < k; ++c) { if (c) f << ' '; f << x0; }
        f << '\n';
    }
    int P = ag.P; // q^dim tuples for (x1..x_dim)
    for (int r = 0; r < nrows; ++r) {
        for (int xi = 1; xi < P; ++xi) { // skip xi==0 (all-zero x1..x_dim)
            const auto& xv = ag.pts[xi];
            for (int x0 = 0; x0 < q; ++x0) {
                for (int c = 0; c < k; ++c) {
                    const auto& pt = ag.pts[M[r][c]];
                    uint8_t val = (uint8_t)x0;
                    for (int d = 0; d < dim; ++d) val = ag.gf.add[val][ag.gf.mul[pt[d]][xv[d]]];
                    if (c) f << ' ';
                    f << (int)val;
                }
                f << '\n';
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <t> <q> <nrows> <min_k_save> <max_k> <step_sec> <threads> <out_dir> [seed]\n", argv[0]);
        return 1;
    }
    int t = atoi(argv[1]), q = atoi(argv[2]), nrows = atoi(argv[3]);
    int min_k_save = atoi(argv[4]), max_k = atoi(argv[5]);
    double step_sec = atof(argv[6]);
    int threads = atoi(argv[7]);
    std::string out_dir = argv[8];
    uint64_t seed = (argc >= 10) ? strtoull(argv[9], nullptr, 10) : 20261212ULL;

    AG ag; ag.init(t, q);
    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    int N = nrows * (qt - q) + q;
    printf("=== CPHF_AFF_TABU t=%d q=%d nrows=%d N=%d (P=%d) target_k=%d..%d ===\n", t, q, nrows, N, ag.P, min_k_save, max_k);
    fflush(stdout);

    // Initialize k = t with an affinely independent simplex in every row
    std::vector<std::vector<int>> cur_M(nrows, std::vector<int>(t, 0));
    for (int r = 0; r < nrows; ++r) {
        cur_M[r][0] = 0; // origin (0,..,0)
        int pw = 1;
        for (int d = 0; d < t - 1; ++d) { cur_M[r][d + 1] = pw; pw *= q; }
    }

    int cur_k = t;
    if(argc>10) {
        std::ifstream state(argv[10]);assert(state);state>>cur_k;assert(cur_k>=t && cur_k<256);
        cur_M.assign(nrows,std::vector<int>(cur_k));
        for(auto &row:cur_M)for(int &p:row){state>>p;assert(state && p>=0 && p<ag.P);}
        std::vector<TSet> init_sets;gen_tsets(cur_k,t,init_sets);int ps[6];
        for(const auto &ts:init_sets){bool cov=false;for(int r=0;r<nrows;r++){for(int j=0;j<t;j++)ps[j]=cur_M[r][ts.c[j]];cov|=ag.covers(ps);}assert(cov);}
        printf("LOADED_STATE k=%d from %s\n",cur_k,argv[10]);fflush(stdout);
    }
    RNG rng(seed);
    while (cur_k < max_k) {
        int nxt_k = cur_k + 1;
        // Greedy pick best initial new column from 1500 random columns
        std::vector<TSet> prev_tm1;
        gen_tsets(cur_k, t - 1, prev_tm1);
        int ntm1 = (int)prev_tm1.size();
        std::vector<Hyperplane> hps((size_t)ntm1 * nrows);
        int pts_buf[6];
        for (int ti = 0; ti < ntm1; ++ti)
            for (int r = 0; r < nrows; ++r) {
                for (int j = 0; j < t - 1; ++j) pts_buf[j] = cur_M[r][prev_tm1[ti].c[j]];
                hps[(size_t)ti * nrows + r] = ag.hyperplane(pts_buf);
            }

        std::vector<int> best_col(nrows, 0);
        int best_m = 1000000000;
        int nsample = (ntm1 < 15000) ? 1500 : 300;
        for (int tr = 0; tr < nsample; ++tr) {
            int col[8];
            for (int r = 0; r < nrows; ++r) col[r] = (int)rng.rand_int(ag.P);
            int m = 0;
            for (int ti = 0; ti < ntm1; ++ti) {
                bool cov = false;
                for (int r = 0; r < nrows; ++r)
                    if (ag.covers_hp(hps[(size_t)ti * nrows + r], col[r])) { cov = true; break; }
                if (!cov) { m++; if (m >= best_m) break; }
            }
            if (m < best_m) {
                best_m = m;
                for (int r = 0; r < nrows; ++r) best_col[r] = col[r];
                if (best_m == 0) break;
            }
        }

        std::vector<std::vector<int>> nxt_M = cur_M;
        for (int r = 0; r < nrows; ++r) nxt_M[r].push_back(best_col[r]);

        if (best_m > 0) {
            auto t0 = std::chrono::steady_clock::now();
            std::vector<std::vector<int>> rep_M; int bm = 0;
            double budget = step_sec;
            bool ok = repair_cphf(ag, nrows, nxt_k, nxt_M, budget, threads, seed + nxt_k * 131ULL, rep_M, bm);
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (!ok) {
                printf("  STOP at k=%d (failed k=%d init_miss=%d best_miss=%d [%.2fs])\n", cur_k, nxt_k, best_m, bm, dt);
                fflush(stdout);
                break;
            }
            nxt_M = std::move(rep_M);
            printf("  k=%d OK (init_miss=%d -> 0 in %.2fs)\n", nxt_k, best_m, dt);
            fflush(stdout);
        }
        cur_M = std::move(nxt_M);
        cur_k = nxt_k;
        std::string state_path=out_dir+"/state_t"+std::to_string(t)+"_q"+std::to_string(q)+"_n"+std::to_string(nrows)+"_s"+std::to_string(seed)+".state";
        {std::ofstream state(state_path);state<<cur_k<<'\n';for(const auto &row:cur_M){for(int p:row)state<<p<<' ';state<<'\n';}}
        if (cur_k >= min_k_save) {
            // Exact verify all C(cur_k, t) t-sets
            std::vector<TSet> all_t;
            gen_tsets(cur_k, t, all_t);
            bool ok = true;
            for (const auto& ts : all_t) {
                bool cov = false;
                for (int r = 0; r < nrows; ++r) {
                    for (int j = 0; j < t; ++j) pts_buf[j] = cur_M[r][ts.c[j]];
                    if (ag.covers(pts_buf)) { cov = true; break; }
                }
                if (!cov) { ok = false; break; }
            }
            if (!ok) { fprintf(stderr, "EXACT VERIFY FAIL at k=%d!\n", cur_k); return 2; }
            std::string fn = out_dir + "/t" + std::to_string(t) + "_k" + std::to_string(cur_k) + "_v" + std::to_string(q) + "__N" + std::to_string(N) + ".txt";
            write_affine_ca(fn, ag, cur_M, nrows, cur_k);
            printf("  >>> SAVED_VALID %s (%d x %d)\n", fn.c_str(), N, cur_k);
            fflush(stdout);
        }
    }
    return 0;
}
