// Develop a saved affine CPHF state (written by wide_affine/extend_affine) into
// the exact covering array those programs write. No search; deterministic.
// Build: g++ -O3 -std=c++17 -fopenmp affine_develop.cpp -o affine_develop
//        (wide_affine.cpp must be in the same directory)
// Usage: affine_develop t q nrows STATE OUTPUT
#define main wide_affine_main
#include "wide_affine.cpp"
#undef main
int main(int argc, char** argv) {
    if (argc != 6) { fprintf(stderr, "Usage: %s t q nrows STATE OUTPUT\n", argv[0]); return 2; }
    int t = atoi(argv[1]), q = atoi(argv[2]), nrows = atoi(argv[3]);
    AG ag; ag.init(t, q);
    std::ifstream state(argv[4]); int k = 0; state >> k;
    if (!state || k < t) { fprintf(stderr, "bad state\n"); return 2; }
    std::vector<std::vector<int>> M(nrows, std::vector<int>(k));
    for (auto& row : M) for (int& p : row) { state >> p; if (!state || p < 0 || p >= ag.P) { fprintf(stderr, "bad state entry\n"); return 2; } }
    std::vector<TSet> all; gen_tsets(k, t, all); int buf[6];
    for (const auto& ts : all) { bool cov = false; for (int r = 0; r < nrows && !cov; ++r) { for (int j = 0; j < t; ++j) buf[j] = M[r][ts.c[j]]; cov = ag.covers(buf); } if (!cov) { fprintf(stderr, "state is not a CPHF\n"); return 1; } }
    write_affine_ca(argv[5], ag, M, nrows, k);
    int qt = 1; for (int i = 0; i < t; ++i) qt *= q;
    printf("DEVELOPED %s N=%d k=%d\n", argv[5], nrows * (qt - q) + q, k);
    return 0;
}
