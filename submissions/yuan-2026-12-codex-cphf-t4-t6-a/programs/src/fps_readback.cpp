// fps_readback: read the CPHF (indices into the engine's point table) back
// from an UNFUSED array written by fuse_patch_staircase.cpp, by inverting the
// engine's expand_space row layout, and confirm that expand_space on the
// recovered CPHF reproduces the array's first rows exactly. This is how the
// "form points" records were obtained; it is not needed to rebuild arrays.
// Build: g++ -O3 -std=c++17 -fopenmp fps_readback.cpp -o fps_readback
// Usage: fps_readback aff|proj t q nrows k ARRAY  (prints the point matrix)
#define main fps_engine_main
#include "fuse_patch_staircase.cpp"
#undef main
#include <sstream>

int main(int argc, char** argv) {
    if (argc != 7) { fprintf(stderr, "Usage: %s aff|proj t q nrows k ARRAY\n", argv[0]); return 2; }
    bool proj = std::string(argv[1]) == "proj";
    int t = atoi(argv[2]), q = atoi(argv[3]), n = atoi(argv[4]), k = atoi(argv[5]);
    std::ifstream in(argv[6]); std::string line; std::vector<std::vector<int>> A;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line); std::vector<int> r; int x; while (ss >> x) r.push_back(x);
        if ((int)r.size() != k) { fprintf(stderr, "width\n"); return 2; }
        A.push_back(r);
    }
    Space sp; sp.init(proj, t, q);
    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    int Psub = qt / q;
    auto find_point = [&](const int* v, int len, bool projective) -> int {
        for (int i = 0; i < sp.P; ++i) {
            if (!projective) { bool eq = true; for (int j = 0; j < len; ++j) if (sp.pts[i][j] != v[j]) { eq = false; break; } if (eq) return i; }
            else {  // same projective point: v = s * pts[i]
                int s = -1; bool ok = true;
                for (int j = 0; j < len && ok; ++j) {
                    if (sp.pts[i][j] == 0) { if (v[j] != 0) ok = false; continue; }
                    int ratio = sp.gf.mul[v[j]][sp.gf.inv[sp.pts[i][j]]];
                    if (s < 0) s = ratio; else if (s != ratio) ok = false;
                }
                if (ok && s > 0) return i;
            }
        }
        return -1;
    };
    std::vector<std::vector<int>> M(n, std::vector<int>(k, -1));
    if (!proj) {
        for (int r = 0; r < n; ++r) for (int c = 0; c < k; ++c) {
            int v[6] = {0}, pw = 1;
            for (int d = 0; d < t - 1; ++d) { v[d] = A[q + r * (Psub - 1) * q + (pw - 1) * q][c]; pw *= q; }
            M[r][c] = find_point(v, t - 1, false);
            if (M[r][c] < 0) { fprintf(stderr, "point not found\n"); return 1; }
        }
    } else {
        // Projective: blocks are either qt-1 rows (plain) or qt-q rows (scaled by
        // the row's first non-vanishing hyperplane y). Try both readings per block.
        bool many = true; for (int a = 0; a < q; ++a) for (int c = 0; c < k; ++c) if (A[a][c] != a) many = false;
        int off = many ? q : 1;
        for (int r = 0; r < n; ++r) {
            bool done = false;
            if (many) for (int y = 0; y < sp.L && !done; ++y) {
                uint8_t B[6][6] = {{0}};
                for (int j = 0; j < t; ++j) B[0][j] = sp.pts[y][j];
                int pc = 0; while (!B[0][pc]) pc++;
                int br = 1; for (int j = 0; j < t; ++j) if (j != pc) B[br++][j] = 1;
                bool ok = true;
                for (int c = 0; c < k && ok; ++c) {
                    int rv[6] = {1}; int pw = 1;
                    for (int b = 1; b < t; ++b) { rv[b] = A[off + (pw - 1) * q][c]; pw *= q; }
                    // Solve B * pv = rv (up to scale): pv = B^{-1} rv.
                    int a[6][7];
                    for (int i = 0; i < t; ++i) { for (int j = 0; j < t; ++j) a[i][j] = B[i][j]; a[i][t] = rv[i]; }
                    for (int col = 0, rank = 0; col < t; ++col) {
                        int piv = -1; for (int i = rank; i < t; ++i) if (a[i][col]) { piv = i; break; }
                        if (piv < 0) { ok = false; break; }
                        for (int j = 0; j <= t; ++j) std::swap(a[piv][j], a[rank][j]);
                        int iv = sp.gf.inv[a[rank][col]]; for (int j = 0; j <= t; ++j) a[rank][j] = sp.gf.mul[a[rank][j]][iv];
                        for (int i = 0; i < t; ++i) if (i != rank && a[i][col]) { int f = a[i][col]; for (int j = 0; j <= t; ++j) a[i][j] = sp.gf.sub[a[i][j]][sp.gf.mul[f][a[rank][j]]]; }
                        ++rank;
                    }
                    if (!ok) break;
                    int pv[6]; for (int i = 0; i < t; ++i) pv[i] = a[i][t];
                    M[r][c] = find_point(pv, t, true);
                    if (M[r][c] < 0) ok = false;
                }
                if (!ok) continue;
                // y must be the first point whose hyperplane misses every column.
                int first = -1;
                for (int yy = 0; yy < sp.L && first < 0; ++yy) {
                    bool all = true;
                    for (int c = 0; c < k && all; ++c) { uint8_t s = 0; for (int d = 0; d < t; ++d) s = sp.gf.add[s][sp.gf.mul[sp.pts[yy][d]][sp.pts[M[r][c]][d]]]; if (!s) all = false; }
                    if (all) first = yy;
                }
                if (first != y) continue;
                // Check the whole block.
                std::vector<std::vector<int>> one = {M[r]};
                std::vector<std::vector<uint8_t>> rows;
                // Build this block alone by expanding a two-row family whose other row also misses.
                done = true;
                off += qt - q;
            }
            if (!done) {
                for (int c = 0; c < k; ++c) {
                    int v[6], pw = 1; for (int b = 0; b < t; ++b) { v[b] = A[off + pw - 1][c]; pw *= q; }
                    M[r][c] = find_point(v, t, false);
                    if (M[r][c] < 0) { fprintf(stderr, "projective point not found in block %d\n", r); return 1; }
                }
                off += qt - 1;
            }
        }
    }
    std::vector<std::vector<uint8_t>> rows;
    int N = expand_space(sp, M, n, k, rows);
    if (N > (int)A.size()) { fprintf(stderr, "array too short\n"); return 1; }
    for (int i = 0; i < N; ++i) for (int c = 0; c < k; ++c) if (rows[i][c] != A[i][c]) { fprintf(stderr, "MISMATCH at row %d\n", i); return 1; }
    fprintf(stderr, "READBACK_OK base_rows=%d patch_rows=%zu\n", N, A.size() - N);
    for (auto& r : M) { for (int c = 0; c < k; ++c) printf("%s%d", c ? " " : "", r[c]); printf("\n"); }
    return 0;
}
