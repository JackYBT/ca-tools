/* omp.h stand-in for replaying a multi-thread run of these programs one thread at a time
   (no OpenMP needed; every parallel region runs once, serially).
   omp_get_thread_num() returns the next entry of the comma-separated list $OMP_EMU_TIDS
   (the last entry repeats; default 0). In cyclic_paws_staircase / fuse_patch_staircase the
   first call is stage 1 (the tabu search) and call 1+e is extension step e; in singer_proj_cphf
   the only call is the search. Choosing the list = choosing which thread of the original run
   to follow at each stage. */
#pragma once
#include <cstdlib>
#include <cstring>
static inline int omp_get_thread_num(void) {
    static int calls = 0;
    const char* s = std::getenv("OMP_EMU_TIDS");
    int want = calls++, idx = 0, val = 0;
    if (!s || !*s) return 0;
    const char* p = s;
    while (true) {
        val = std::atoi(p);
        const char* c = std::strchr(p, ',');
        if (idx == want || !c) return val;
        p = c + 1; idx++;
    }
}
static inline int omp_get_num_threads(void) { return 1; }
static inline int omp_get_max_threads(void) { return 1; }
