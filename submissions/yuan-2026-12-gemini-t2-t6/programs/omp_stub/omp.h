/* serial stand-in for OpenMP (no OpenMP runtime on this machine): pragmas are ignored,
   so every parallel region runs once as thread 0 */
#pragma once
static inline int omp_get_thread_num(void) { return 0; }
static inline int omp_get_num_threads(void) { return 1; }
static inline int omp_get_max_threads(void) { return 1; }
static inline void omp_set_num_threads(int n) { (void)n; }
