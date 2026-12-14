// bin_regen.cpp: rebuild a bin_orbit_t78910 output array from its record: the starter words the
// greedy added (one per complement-closed cyclic orbit, in the order they were added) and the
// patch rows of the hybrid-patch cutoff.  rotr_k, expand_orbit, unique_shifts and write_bin_ca are
// copied unchanged from programs/bin_orbit_t78910.cpp; the rows are written exactly as that
// program writes them: 0...0, 1...1, the sorted orbit of each word, then the patch rows.
// Build: c++ -O2 -std=c++17 -o bin_regen bin_regen.cpp
// Usage: bin_regen RECORD [OUT]
// Record: "BINREC t k", "WORDS n" + n lines, "PATCH m" + m lines; every word/row is a 0/1 string
// whose j-th character is column j.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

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

static uint64_t parse_bits(const std::string& s) {
    uint64_t v = 0; for (size_t c = 0; c < s.size(); ++c) if (s[c] == '1') v |= (1ULL << c); return v;
}

int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s RECORD [OUT]\n", argv[0]); return 2; }
    std::ifstream in(argv[1]);
    if (!in) { fprintf(stderr, "cannot open %s\n", argv[1]); return 1; }
    std::string tok; int t, k, n, m;
    in >> tok >> t >> k; if (tok != "BINREC") { fprintf(stderr, "bad header\n"); return 1; }
    uint64_t kmask = (1ULL << k) - 1ULL;
    std::vector<uint64_t> rows; rows.push_back(0ULL); rows.push_back(kmask);
    in >> tok >> n; if (tok != "WORDS") { fprintf(stderr, "bad WORDS\n"); return 1; }
    for (int i = 0; i < n; ++i) { std::string w; in >> w; if ((int)w.size() != k) { fprintf(stderr, "bad word\n"); return 1; }
        auto orb = expand_orbit(parse_bits(w), k, kmask); rows.insert(rows.end(), orb.begin(), orb.end()); }
    in >> tok >> m; if (tok != "PATCH") { fprintf(stderr, "bad PATCH\n"); return 1; }
    for (int i = 0; i < m; ++i) { std::string w; in >> w; if ((int)w.size() != k) { fprintf(stderr, "bad row\n"); return 1; } rows.push_back(parse_bits(w)); }
    if (!in) { fprintf(stderr, "truncated record\n"); return 1; }
    write_bin_ca(argc > 2 ? argv[2] : "/dev/stdout", rows, k);
    return 0;
}
