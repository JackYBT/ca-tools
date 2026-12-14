// fps_regen: rebuild an array written by fuse_patch_staircase.cpp (the
// "fuse-before-patch" cyclic CPHF staircase engine) from a record of its
// search output, using the engine's own expand_space, fuse_rows, patch_uncov
// and write_ca_file routines (included verbatim below).
//
// The engine's search stages (multi-threaded cyclic tabu, coordinate-descent
// column extension) are not bit-reproducible, so the record holds what they
// found: the CPHF (all k columns, the first k_base found by the cyclic stage
// and the rest by column extension). The patch stage is replayed exactly: the
// engine runs 12 independent greedy restarts, restart j seeded with
// seed + j*999983 + 17 where seed = base_seed + (k - k_base)*7777, and keeps a
// smallest one; the record names base_seed and the restart j it kept.
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off -fopenmp fps_regen.cpp -o fps_regen
//        (fuse_patch_staircase.cpp must be in the same directory)
// Usage: fps_regen RECORD OUTPUT
//
// Record format (whitespace separated, '#' lines ignored):
//   FPS_RECORD_V1
//   kind t q out_v nrows k_base k        kind = aff | proj
//   patch none | patch replay BASE_SEED RESTART | patch rows COUNT
//   form points        then nrows lines of k indices into the engine's
//                      point table (exact engine row order; used unfused)
//   form codes CONST   then, per CPHF row, t lines of k field elements:
//                      a generator matrix of that row's linear code (read
//                      back from the array; fused arrays are sorted by the
//                      engine so only the row set matters). CONST=1 adds the
//                      q constant rows.
//   patch rows: COUNT explicit rows of k symbols follow the matrices.
// Floating point: the engine's greedy patch scores rows with doubles. The
// search binaries were built with g++ -O3 -march=native on x86-64, where GCC
// contracts two multiply-adds in patch_uncov into FMA instructions. To make the
// replay independent of compiler and CPU, patch_uncov_fma below is the
// engine's patch_uncov copied verbatim except that those two multiply-adds are
// written as std::fma; build this file with -ffp-contract=off. (Verified: the
// plain function built without contraction does not reproduce every array.)
#define main fps_engine_main
#include "fuse_patch_staircase.cpp"
#undef main
#include <sstream>
#include <functional>
#include <cmath>

static std::vector<std::vector<uint8_t>> patch_uncov_fma(int t, int q, int k,
                                              const std::vector<std::vector<uint8_t>>& base_rows,
                                              const std::vector<TSet>& ulist_in, int n_restarts, int threads, uint64_t seed,
                                              int* active_u_out = nullptr) {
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
    if (U == 0) return {};

    std::vector<uint8_t> is_act(k, 0);
    std::vector<std::vector<int>> col_to_u(k);
    for (int ui = 0; ui < U; ++ui)
        for (int j = 0; j < t; ++j) { is_act[ulist[ui].c[j]] = 1; col_to_u[ulist[ui].c[j]].push_back(ui); }
    std::vector<int> act_cols;
    for (int c = 0; c < k; ++c) if (is_act[c]) act_cols.push_back(c);

    std::vector<std::vector<uint8_t>> best_patch;
    std::atomic<int> best_sz(1000000000);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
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
        while (tot_rem > 0) {
            if ((int)patch.size() >= best_sz.load(std::memory_order_relaxed)) break;
            int max_rc = 0, pick_u = -1, cnt = 0;
            for (int ui = 0; ui < U; ++ui) {
                if (rem_cnt[ui] > max_rc) { max_rc = rem_cnt[ui]; pick_u = ui; cnt = 1; }
                else if (rem_cnt[ui] == max_rc && max_rc > 0 && rng.rand_int(++cnt) == 0) pick_u = ui;
            }
            if (pick_u < 0) break;
            { size_t w = 0; for (uint32_t code : rem_list[pick_u]) if (need[pick_u][code]) rem_list[pick_u][w++] = code; rem_list[pick_u].resize(w); }
            int ncands = std::min((int)rem_list[pick_u].size(), 8);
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
                            double w = std::fma(0.05, (double)rem_cnt[ui], 1.0) + (rem_cnt[ui] == max_rc ? 10.0 : 0.0);  // FMA as on the search machine
                            uint32_t bc = 0;
                            for (int j = 0; j < t; ++j) bc = bc * q + (j == cpos ? 0 : row[u.c[j]]);
                            uint32_t mc = pow_q[t - 1 - cpos];
                            for (int v = 0; v < q; ++v) if (need[ui][bc + v * mc]) sym_sc[v] += w;
                        } else if (n_un == 1) {
                            uint32_t bc = 0;
                            for (int j = 0; j < t; ++j) bc = bc * q + ((j == cpos || j == upos) ? 0 : row[u.c[j]]);
                            uint32_t mc = pow_q[t - 1 - cpos], mu = pow_q[t - 1 - upos];
                            double w = 0.05 * (1.0 + (rem_cnt[ui] == max_rc ? 5.0 : 0.0));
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
                    if (need[ui][code]) tot_sc += (rem_cnt[ui] == max_rc ? 1.0 + 10.0 : std::fma(0.05, (double)rem_cnt[ui], 1.0));  // FMA as on the search machine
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
    return best_patch;
}


static std::vector<std::string> tokens(std::istream& in) {
    std::vector<std::string> out; std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line); std::string w;
        while (ss >> w) out.push_back(w);
    }
    return out;
}

static int rank_of(const GF& gf, std::vector<std::array<uint8_t, 6>> a, int t) {
    int rows = (int)a.size(), rank = 0;
    for (int c = 0; c < t && rank < rows; ++c) {
        int p = -1;
        for (int i = rank; i < rows; ++i) if (a[i][c]) { p = i; break; }
        if (p < 0) continue;
        std::swap(a[p], a[rank]);
        uint8_t iv = gf.inv[a[rank][c]];
        for (int j = 0; j < t; ++j) a[rank][j] = gf.mul[a[rank][j]][iv];
        for (int i = 0; i < rows; ++i) if (i != rank && a[i][c]) {
            uint8_t f = a[i][c];
            for (int j = 0; j < t; ++j) a[i][j] = gf.sub[a[i][j]][gf.mul[f][a[rank][j]]];
        }
        ++rank;
    }
    return rank;
}

int main(int argc, char** argv) {
    if (argc != 3) { fprintf(stderr, "Usage: %s RECORD OUTPUT\n", argv[0]); return 2; }
    std::ifstream in(argv[1]);
    if (!in) { fprintf(stderr, "cannot read record\n"); return 2; }
    auto w = tokens(in); size_t p = 0;
    auto next = [&]() -> std::string { if (p >= w.size()) { fprintf(stderr, "truncated record\n"); exit(2); } return w[p++]; };
    auto nexti = [&]() { return std::stoll(next()); };
    if (next() != "FPS_RECORD_V1") { fprintf(stderr, "bad magic\n"); return 2; }
    std::string kind = next();
    int t = (int)nexti(), q = (int)nexti(), out_v = (int)nexti(), nrows = (int)nexti(), k_base = (int)nexti(), k = (int)nexti();
    if (next() != "patch") { fprintf(stderr, "expected patch\n"); return 2; }
    std::string pmode = next(); uint64_t base_seed = 0; int restart = -1, prow_count = 0;
    if (pmode == "replay") { base_seed = (uint64_t)nexti(); restart = (int)nexti(); }
    else if (pmode == "rows") prow_count = (int)nexti();
    else if (pmode != "none") { fprintf(stderr, "bad patch mode\n"); return 2; }
    if (next() != "form") { fprintf(stderr, "expected form\n"); return 2; }
    std::string form = next();
    Space sp; sp.init(kind == "proj", t, q);
    // Column vectors per CPHF row: aff -> (1, point), proj -> point; codes -> generator columns.
    std::vector<std::vector<std::array<uint8_t, 6>>> vec(nrows, std::vector<std::array<uint8_t, 6>>(k));
    std::vector<std::vector<uint8_t>> base_rows;
    if (form == "points") {
        std::vector<std::vector<int>> M(nrows, std::vector<int>(k));
        for (auto& row : M) for (int& x : row) { x = (int)nexti(); if (x < 0 || x >= sp.P) { fprintf(stderr, "bad point\n"); return 2; } }
        for (int r = 0; r < nrows; ++r) for (int c = 0; c < k; ++c) {
            std::array<uint8_t, 6> v{};
            if (kind == "proj") for (int j = 0; j < t; ++j) v[j] = sp.pts[M[r][c]][j];
            else { v[0] = 1; for (int j = 0; j < t - 1; ++j) v[j + 1] = sp.pts[M[r][c]][j]; }
            vec[r][c] = v;
        }
        expand_space(sp, M, nrows, k, base_rows);
        if (out_v < q) base_rows = fuse_rows(base_rows, k, out_v);
    } else if (form == "codes") {
        if (out_v >= q) { fprintf(stderr, "codes form is only for fused (sorted) arrays\n"); return 2; }
        int cst = (int)nexti();
        std::vector<std::vector<std::vector<uint8_t>>> G(nrows, std::vector<std::vector<uint8_t>>(t, std::vector<uint8_t>(k)));
        for (int r = 0; r < nrows; ++r) for (int j = 0; j < t; ++j) for (int c = 0; c < k; ++c) {
            long long x = nexti(); if (x < 0 || x >= q) { fprintf(stderr, "bad code entry\n"); return 2; }
            G[r][j][c] = (uint8_t)x; vec[r][c][j] = (uint8_t)x;
        }
        int qt = 1; for (int j = 0; j < t; ++j) qt *= q;
        std::vector<std::vector<uint8_t>> rows;
        if (cst) for (int a = 0; a < q; ++a) rows.emplace_back(k, (uint8_t)a);
        for (int r = 0; r < nrows; ++r)
            for (int code = 0; code < qt; ++code) {
                int y[6], z = code; for (int j = 0; j < t; ++j) { y[j] = z % q; z /= q; }
                std::vector<uint8_t> row(k, 0);
                for (int c = 0; c < k; ++c) { uint8_t s = 0; for (int j = 0; j < t; ++j) s = sp.gf.add[s][sp.gf.mul[y[j]][G[r][j][c]]]; row[c] = s; }
                rows.push_back(std::move(row));
            }
        base_rows = fuse_rows(rows, k, out_v);
    } else { fprintf(stderr, "bad form\n"); return 2; }
    auto covered = [&](const int* cols) {
        for (int r = 0; r < nrows; ++r) {
            std::vector<std::array<uint8_t, 6>> a(t);
            for (int j = 0; j < t; ++j) a[j] = vec[r][cols[j]];
            if (rank_of(sp.gf, a, t) == t) return true;
        }
        return false;
    };
    // The base columns must form a perfect CPHF; extension columns may leave
    // uncovered t-sets, listed in the engine's order (by new column, then lex).
    std::vector<TSet> cum_uncov; int cols[6];
    for (int new_c = t - 1; new_c < k; ++new_c) {
        std::function<void(int, int)> rec = [&](int st, int dep) {
            if (dep == t - 1) {
                cols[t - 1] = new_c;
                if (!covered(cols)) {
                    if (new_c < k_base) { fprintf(stderr, "base columns are not a perfect CPHF\n"); exit(1); }
                    TSet u{}; for (int j = 0; j < t; ++j) u.c[j] = (uint16_t)cols[j]; cum_uncov.push_back(u);
                }
                return;
            }
            for (int c = st; c <= new_c - (t - 1 - dep); ++c) { cols[dep] = c; rec(c + 1, dep + 1); }
        };
        rec(0, 0);
    }
    std::vector<std::vector<uint8_t>> patch;
    if (pmode == "replay") {
        if (cum_uncov.empty()) { fprintf(stderr, "nothing to patch\n"); return 1; }
        uint64_t seed = base_seed + (uint64_t)(k - k_base) * 7777ULL;
        int act = 0;
        patch = patch_uncov_fma(t, out_v, k, base_rows, cum_uncov, 1, 1, seed + (uint64_t)restart * 999983ULL, &act);
        if (patch.empty()) { fprintf(stderr, "patch replay failed\n"); return 1; }
    } else if (pmode == "rows") {
        for (int i = 0; i < prow_count; ++i) {
            std::vector<uint8_t> row(k);
            for (int c = 0; c < k; ++c) { long long x = nexti(); if (x < 0 || x >= out_v) { fprintf(stderr, "bad patch symbol\n"); return 2; } row[c] = (uint8_t)x; }
            patch.push_back(std::move(row));
        }
    } else if (!cum_uncov.empty()) { fprintf(stderr, "uncovered t-sets but no patch\n"); return 1; }
    write_ca_file(argv[2], base_rows, patch, k);
    printf("REBUILT %s N=%zu (base %zu + patch %zu) k=%d v=%d uncovered_tsets=%zu\n", argv[2], base_rows.size() + patch.size(), base_rows.size(), patch.size(), k, out_v, cum_uncov.size());
    return 0;
}
