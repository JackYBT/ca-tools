# How these arrays were built

Construction:
All arrays come from covering perfect hash families (CPHFs; Sherwood, Martirosyan and Colbourn 2006) over a
finite field GF(q). Each CPHF row is a set of k vectors (one per column); it is expanded into the q^t rows of the
linear (projective) or affine code it spans, and the arrays of all CPHF rows are united with repeated rows removed.
The CPHFs were found by search programs written and run by AI agents (OpenAI Codex; some engines and CPHFs come from earlier runs by Google Gemini and are
reused here, see "Who wrote which program" below):
- graph-overlap affine CPHFs: the CPHF rows share coordinate functions along the edges of a path or a matching, which
  makes their evaluation rows overlap (N = n(q^t - q) + q - E(q^2 - q)); found by tabu search (graph_overlap_blocks)
  and by exact whole-column completion (complete_column: enumerate shared coordinates and private points, intersect
  feasible-point bitsets for the last component; every result is rank-checked);
- homogeneous CPHFs whose columns share a common 2- or 3-dimensional head (shared evaluation space,
  N = n(q^t - q^s) + q^s): tabu search (shared_general) and joint completion of a projective head with private tails
  (joint_shared);
- cyclic (Singer orbit) affine and projective CPHFs: tabu search over orbit offsets and multipliers, column deletion
  by hitting set, coordinate-descent column extension; the expanded array is first fused to v = q-1 symbols
  (symbol fusion, Colbourn, Keri, Rivas Soriano and Schlage-Puchta 2010) and the few t-sets the extended CPHF
  misses are then covered by greedy patch rows (fuse_patch_staircase, cyclic_paws_staircase); affine column
  extension of a stored CPHF (wide_affine.cpp, Gemini's tabu solver cphf_aff_tabu.cpp with a state
  load/save added by Codex); the projective Singer CPHF behind CA(57109;4,34,13)
  (projective_cyclic) with a maximum column subset and evaluation-row alignment (pg_select);
- row-sharing transformations of two published CPHFs (A. Jose; C. Smolen): independent column scalings that make
  evaluation lines with a common zero set coincide (align_tree), or make a 2-dimensional row space common (align2).
Derived steps (exact checks; see "How exact the rebuilds are" for the time limits): column restriction and symbol fusion with removal of repeated rows; deletion of a
constant row after checking every t-tuple it was the only row to cover (prune_constants); deletion of patch rows
that are not needed (prune_patch, exact tuple counts on the t-sets the CPHF misses); exact redundant-row deletion
(prune_redundant); removal of the all-zero row after fusion 13 -> 12 (fuse_zero; at most 15 < 16 binary preimages).

Summary: all 75 arrays of these two folders are rebuilt exactly (identical canonical sha256) by
programs/regen.py, checked for every array. 13 of them are also reproduced exactly by rerunning the search step that
wrote the record (marked "[rerun: ... identical ...]"). 26 are rebuilt exactly from records that the search programs
saved themselves (CPHF / search state files). 36 are rebuilt exactly from records READ BACK from the arrays: the
Gemini fuse-before-patch engine (fuse_patch_staircase.cpp, cyclic_paws_staircase.cpp) and the earlier
affine_cphf_t4.cpp do not save their CPHF, so the CPHF was recovered from the array with programs/src/fps_readback.cpp
or readback_codes.py (or by reading the unit-vector rows of the affine layout); for those the record also names the run
seed and the kept patch restart, and the patch rows are replayed, except for the two direct-patch parents
(t4_k42_v15, t4_k35_v10), whose patch rows are shipped as they are because the thread order they depend on was not
recorded, and the cyclic_paws_staircase parent of CA_4035_4_132_5.txt, whose 311 patch rows are shipped as they are
(that engine's patch routine is not replayed). Every array line below says "[record read back from the array]" or "[record saved by the search]".
Other reruns: graph_overlap_blocks (t4_k23_v5) and shared_general (t5_k20_v4, t5_k18_v5, t6_k12_v4, t6_k14_v4,
t6_k17_v4) gave valid arrays of the same N but different arrays; t5_k15_v4 found no cover in 70 s on one thread;
the fuse_patch_staircase run behind t4_k120_v4 gave N=1847 instead of 1838, and the Gemini 12-thread run behind
t4_k77..90_v6 reached only k=84 at N=10688 on one thread.

Built from:
CA(4084; 5, 22, 4) and CA(1449; 6, 13, 3) start from two CPHF families of the table, read from table/cphf_families/:
- CPHF_4_22_4_5_00b8386f.txt: the CPHF of CA_4093_5_22_4.txt, Arun Jose
  (https://github.com/falconcine/cphf-covering-arrays, families/CPHF_4_22_GF4_t5.txt).
- CPHF_2_13_3_6_1efc6857.txt: the CPHF of CA_1457_6_13_3.txt, Christopher Smolen (cyclic CPHF search, symcphf).
All other arrays: N/A (their records are outputs of the search programs in programs/src).

Program:
Everything is in programs/ (run commands from the submission folder):
- programs/regen.py rebuilds one array exactly from its record: `python3 programs/regen.py FILE [OUTPUT]`
  (`--all OUTDIR` for every array). programs/recipes.json lists, per array, the record and the deterministic steps.
  regen.py needs only a C++17 compiler and Python 3; it builds serially. It compiles the C++ helpers on first
  use into programs/build/ with $CXX (default g++) `-std=c++17 -O2` (fps_regen.cpp also -ffp-contract=off;
  prune_redundant.cpp -O3 -pthread), adding -fopenmp if the compiler accepts it and otherwise (e.g. Apple clang,
  or OPENMP_FLAGS="") using the serial stand-in programs/omp_stub/omp.h; no rebuild step uses OpenMP threads, so
  the result is the same either way (prune_redundant alone uses two plain threads that split exact counting). Only CA_4084_5_22_4.txt and CA_1449_6_13_3.txt also need Python >= 3.10 with numpy and scipy (align_tree.py and align2.py, the
  search programs themselves, are rerun); all other arrays need no Python packages.
  Table families are read from ../../table/ (set CATOOLS_TABLE to change).
- programs/records/: the search outputs that rebuild the arrays: GRAPH_OVERLAP_V1 states (graph-overlap CPHFs),
  joint_shared and shared_general states/matrices (head labels + private points), an affine point state
  (wide_affine, CA_131048_5_37_8.txt), and FPS_RECORD_V1 files for the two fuse_patch_staircase arrays
  (CA_189819_4_43_15.txt, CA_26163_6_29_4.txt). records/search_inputs/ holds the warm or
  near-CPHF input states needed to rerun the search steps named below.
- programs/src/: the search programs and drivers as run (graph_overlap_blocks.cpp, complete_column.cpp,
  joint_shared.cpp, shared_general.cpp, wide_affine.cpp, projective_cyclic.cpp, fuse_patch_staircase.cpp,
  cyclic_paws_staircase.cpp, affine_cphf_t4.cpp, pg_select.py, align2.py, align_tree.py, prune_constants.cpp,
  prune_patch.cpp, prune_redundant.cpp and the Python drivers *_search.py / run_*.py that chose seeds and settings),
  plus the rebuild helpers written for this submission: fps_regen.cpp, affine_develop.cpp, affine_t4_develop.py,
  family_to_dump.py, and the readback tools fps_readback.cpp / readback_codes.py.
Build a search program the way it was built: `g++ -O3 -march=native -fopenmp -std=c++17 programs/src/NAME.cpp -o NAME`.

How exact the rebuilds are:
- Every array below is rebuilt exactly (identical canonical sha256) by `python3 programs/regen.py FILE`; this was
  run for every array. The record is the CPHF or state the search program wrote; regen.py only develops it (and
  applies the listed deterministic steps).
- The searches are time-limited and mostly multi-threaded, so a rerun generally gives a valid array of the same
  size but not the same one. Single steps with one thread are deterministic and reproduce the record exactly; this
  was checked for the arrays marked "search rerun ... identical" below.
- fuse_patch_staircase arrays (Gemini engine): the base rows are the developed CPHF (fused to v = q-1 and sorted,
  as the engine writes them); the record gives the CPHF (read back from the array as one generator matrix per CPHF
  row; for unfused arrays the engine's own point indices), the number of base columns, the run's seed and which of
  the engine's 12 greedy patch restarts was kept. fps_regen.cpp replays that restart with the engine's own code.
  The search machine's g++ -O3 -march=native contracted two multiply-adds in the patch scoring into FMA
  instructions; fps_regen.cpp copies the patch routine with those two written as std::fma, so the replay does not
  depend on compiler or CPU. For the two direct-patch arrays (patch at the cyclic stage, k0) the order in which the
  threads listed the uncovered t-sets was not recorded, so their records contain the patch rows themselves.
- Time limits: align_tree.py, align2.py, pg_select.py, prune_patch and prune_redundant have time budgets (regen.py
  passes the original budgets to the Python programs, 600 s to prune_patch and 3600 s to prune_redundant). Within
  the budget they make no random choices and finished here in seconds; on a much slower machine a budget could run
  out and the step would stop with a different (or no) result.
- The drivers (*_search.py, run_*.py, fuse_zero.py) are shipped as run, to document the seeds and settings. They
  also read the run's checking files (kit/records.json, kit/BASELINE.tsv, receipts/) and import its checking script
  (check_daemon_v2.py), which are run glue and are not included; regen.py does not use the drivers. The binary names
  they call map to sources as follows: bin/complete_column, complete_column_v2, complete_column_v3 =
  complete_column.cpp; bin/graph_blocks = graph_overlap_blocks.cpp;
  bin/joint_shared = joint_shared.cpp; bin/shared = shared_general.cpp; bin/wide and bin/extend = wide_affine.cpp
  (extend = the same file before it gained the q = 16..25 field tables); bin/fps = fuse_patch_staircase.cpp;
  bin/projective = projective_cyclic.cpp; bin/prune_constants, bin/prune_patch, bin/prune_redundant = same-named
  .cpp.
- Who wrote which program: OpenAI Codex wrote graph_overlap_blocks.cpp, complete_column.cpp, joint_shared.cpp,
  shared_general.cpp, projective_cyclic.cpp, pg_select.py, align2.py, align_tree.py, the prune_*.cpp programs and
  the drivers. Google Gemini (earlier runs) wrote fuse_patch_staircase.cpp, cyclic_paws_staircase.cpp,
  affine_cphf_t4.cpp and the tabu solver cphf_aff_tabu.cpp that wide_affine.cpp is (Codex added the state load/save
  and fixed step budget). The rebuild helpers fps_regen.cpp, fps_readback.cpp, readback_codes.py,
  affine_develop.cpp, affine_t4_develop.py, family_to_dump.py and regen.py were written for this submission
  (Anthropic Claude).
- SEED values below are the exact seeds of the run that produced the record (from the run logs and the drivers).

One line per array (rebuild command, then the search that produced the record):

CA(189819; 4, 43, 15)  CA_189819_4_43_15.txt  python3 programs/regen.py CA_189819_4_43_15.txt   (exact from the record)  [search: cyclic_search.py: fps aff 4 16 7 6 2 90 36 16 250 192494 2 staging 8015060 15 (fuse_patch_staircase.cpp, 2 threads) (array t4_k43_v15__N.._fps_ep; patch restart 5 of 12); then redundancy_search.py: prune_constants 4 43 15 PARENT OUT 15]  [search not rerun]  [record read back from the array]
CA(2032; 5, 12, 4)  CA_2032_5_12_4.txt  python3 programs/regen.py CA_2032_5_12_4.txt   (exact from the record)  [search: run_shared.py: shared_general 5 4 2 12 2 70 2 OUT 92015]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): identical array]  [record saved by the search]
CA(2944; 5, 15, 4)  CA_2944_5_15_4.txt  python3 programs/regen.py CA_2944_5_15_4.txt   (exact from the record)  [search: run_shared.py: shared_general 5 4 3 15 3 70 2 OUT 92058 HEADS (heads.py head set; its first k lines are the labels in the record)]  [rerun: search rerun on 2026-12-13 (1 thread, 70 s): no cover found in the time limit]  [record saved by the search]
CA(3040; 5, 16, 4)  CA_3040_5_16_4.txt  python3 programs/regen.py CA_3040_5_16_4.txt   (exact from the record)  [search: walk_search.py: complete_column t q n k graph 50 OUT WARM 2094884 CAP (one thread; WARM = previous walk state; CAP 0 if t=4 and q<=5, else 48) [t=5 q=4 n=3 path k=16]]  [search not rerun]  [record saved by the search]
CA(4048; 5, 20, 4)  CA_4048_5_20_4.txt  python3 programs/regen.py CA_4048_5_20_4.txt   (exact from the record)  [search: run_shared.py: shared_general 5 4 4 20 2 70 2 OUT 92021]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): valid, same N, different array]  [record saved by the search]
CA(4060; 5, 21, 4)  CA_4060_5_21_4.txt  python3 programs/regen.py CA_4060_5_21_4.txt   (exact from the record)  [search: walk_search.py: complete_column t q n k graph 50 OUT WARM 2090446 CAP (one thread; WARM = previous walk state; CAP 0 if t=4 and q<=5, else 48) [t=5 q=4 n=4 matching k=21]]  [search not rerun]  [record saved by the search]
CA(4084; 5, 22, 4)  CA_4084_5_22_4.txt  python3 programs/regen.py CA_4084_5_22_4.txt   (exact from the record)  [search: run_public_align.py: align_tree.py CPHF_4_22_4_5_00b8386f.txt --t 5 --q 4 --masks-per-edge 6 --verify-rank (no random choices; time-limited, finishes in a few seconds)]  [rerun: search rerun on 2026-12-13: identical array]  [record saved by the search]
CA(9325; 5, 18, 5)  CA_9325_5_18_5.txt  python3 programs/regen.py CA_9325_5_18_5.txt   (exact from the record)  [search: run_shared.py: shared_general 5 5 3 18 2 70 2 OUT 92025]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): valid, same N, different array]  [record saved by the search]
CA(50323; 5, 23, 7)  CA_50323_5_23_7.txt  python3 programs/regen.py CA_50323_5_23_7.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 6090743 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=5 q=7 n=3 s=2 phase 0 attempt 11]]  [search not rerun]  [record saved by the search]
CA(97280; 5, 24, 8)  CA_97280_5_24_8.txt  python3 programs/regen.py CA_97280_5_24_8.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 7091044 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=5 q=8 n=3 s=3 phase 1 attempt 211]]  [search not rerun]  [record saved by the search]
CA(98176; 5, 26, 8)  CA_98176_5_26_8.txt  python3 programs/regen.py CA_98176_5_26_8.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 6090854 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=5 q=8 n=3 s=2 phase 0 attempt 22]]  [search not rerun]  [record saved by the search]
CA(130880; 5, 36, 8)  CA_130880_5_36_8.txt  python3 programs/regen.py CA_130880_5_36_8.txt   (exact from the record)  [search: search.py: shared_general 5 8 4 36 2 180 2 OUT 2026629376 "" WARM (WARM = its k=35 state, shipped as programs/records/search_inputs/t5_k36_v8.warm.state)]  [rerun: search rerun on 2026-12-13 (1 thread) from the shipped WARM state: identical array]  [record saved by the search]
CA(131048; 5, 37, 8)  CA_131048_5_37_8.txt  python3 programs/regen.py CA_131048_5_37_8.txt   (exact from the record)  [search: wide_search.py: wide_affine 5 8 4 37 40 100 2 OUT 380804 STATE36 (STATE36 = the t5_k36_v8 CPHF converted to affine points; 2 threads; the record is the state the program saved)]  [search not rerun]  [record saved by the search]
CA(176985; 5, 27, 9)  CA_176985_5_27_9.txt  python3 programs/regen.py CA_176985_5_27_9.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 6090933 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=5 q=9 n=3 s=2 phase 0 attempt 1]]  [search not rerun]  [record saved by the search]
CA(1449; 6, 13, 3)  CA_1449_6_13_3.txt  python3 programs/regen.py CA_1449_6_13_3.txt   (exact from the record)  [search: run_public_align.py: align2.py on CPHF_2_13_3_6_1efc6857 (as PGCPHF dump) --seconds 100 --verify-rank (no random choices; time-limited, finishes in a few seconds)]  [rerun: search rerun on 2026-12-13: identical array]  [record saved by the search]
CA(8128; 6, 12, 4)  CA_8128_6_12_4.txt  python3 programs/regen.py CA_8128_6_12_4.txt   (exact from the record)  [search: run_shared.py: shared_general 6 4 2 12 3 70 2 OUT 92066 HEADS (heads.py head set; its first k lines are the labels in the record)]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): valid, same N, different array]  [record saved by the search]
CA(12160; 6, 14, 4)  CA_12160_6_14_4.txt  python3 programs/regen.py CA_12160_6_14_4.txt   (exact from the record)  [search: run_shared.py: shared_general 6 4 3 14 3 70 2 OUT 92069 HEADS (heads.py head set; its first k lines are the labels in the record)]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): valid, same N, different array]  [record saved by the search]
CA(16192; 6, 17, 4)  CA_16192_6_17_4.txt  python3 programs/regen.py CA_16192_6_17_4.txt   (exact from the record)  [search: run_shared.py: shared_general 6 4 4 17 3 70 2 OUT 92072 HEADS (heads.py head set; its first k lines are the labels in the record)]  [rerun: search rerun on 2026-12-13 (1 thread, same seed): valid, same N, different array]  [record saved by the search]
CA(16336; 6, 18, 4)  CA_16336_6_18_4.txt  python3 programs/regen.py CA_16336_6_18_4.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 7100531 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=6 q=4 n=4 s=2 phase 1 attempt 89]]  [search not rerun]  [record saved by the search]
CA(20416; 6, 22, 4)  CA_20416_6_22_4.txt  python3 programs/regen.py CA_20416_6_22_4.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 7100459 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=6 q=4 n=5 s=2 phase 1 attempt 7]]  [search not rerun]  [record saved by the search]
CA(26163; 6, 29, 4)  CA_26163_6_29_4.txt  python3 programs/regen.py CA_26163_6_29_4.txt   (exact from the record)  [search: cyclic_search.py: fps aff 6 4 11 3 6 90 27 18 250 28931 2 staging 8014545 0 (fuse_patch_staircase.cpp, 2 threads); patch restart 7 of 12]  [search not rerun]  [record read back from the array]
CA(46625; 6, 16, 5)  CA_46625_6_16_5.txt  python3 programs/regen.py CA_46625_6_16_5.txt   (exact from the record)  [search: joint_search.py: joint_shared WARM k BUDGET OUT 6100628 64 (one thread, BUDGET <= 35 s, WARM = previous family state) [t=6 q=5 n=3 s=3 phase 0 attempt 95]]  [search not rerun]  [record saved by the search]

AI tools used: yes
