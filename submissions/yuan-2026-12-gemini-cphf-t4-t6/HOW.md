# How these arrays were built

Construction: covering perfect hash families (CPHF) expanded to covering arrays (G. B. Sherwood, S. S. Martirosyan and
C. J. Colbourn, Covering arrays of higher strength from permutation vectors, J. Combin. Des. 14 (2006) 202-213), over
the affine space AG(t-1, q) or the projective space PG(t-1, q), q = v a prime power. A CPHF here is an n x k matrix of
points. Affine: row r of the CPHF with points x_1..x_k of F_q^(t-1) gives the q^t rows (x0 + <x_c, y>)_c, y in F_q^(t-1),
x0 in F_q; the q constant rows are shared, so N = n(q^t - q) + q. Projective: points v_c of F_q^t give the rows
(<v_c, y>)_c for y != 0, plus one zero row, N = n(q^t - 1) + 1; when at least two CPHF rows avoid a hyperplane y^perp,
those rows are rescaled to the affine form and share q constant rows. A t-set of columns is covered by a CPHF row when
its t points are in general position (affinely / linearly independent). The CPHFs were searched in cyclic form: column
b*d + j of row r is the point with index off[r][b] + (j * mul[r] mod d) * (L/d) in the Singer-cycle order of the L
non-zero affine (L = q^(t-1) - 1) or projective (L = (q^t-1)/(q-1)) points, d | L, so only the n*B offsets and n
multipliers are searched, by a tabu search with additive clause weights (PAWS; J. Thornton, D. N. Pham, S. Bain and
V. Ferreira Jr., Additive versus multiplicative clause weighting for SAT, AAAI 2004; cf. R. A. Walker II and
C. J. Colbourn, Tabu search for covering arrays using permutation vectors, J. Statist. Plann. Inference 139 (2009)
69-80) that minimises the number of uncovered orbits of t-sets. Stage 2 deletes columns greedily until every t-set is
covered (a hitting set of the uncovered t-sets). Stage 3 adds columns one at a time (coordinate descent: each of the n
points of the new column is moved in turn to the point that leaves the fewest t-sets uncovered among those not covered
by the other rows), and the t-sets that the CPHF still misses are covered by patch rows chosen greedily and appended
after the expanded rows ("bottleneck patch", best of 6 or 12 randomised restarts), N = N_CPHF + R. The array
CA(26241; 4, 91, 9) is a pure projective CPHF(4; 91, PG(3,9)) from the same cyclic search in singer_proj_cphf.cpp
(stages 1 and 2 only). None of the 37 arrays of this folder is fused to fewer symbols and none has patch rows beyond
those of the patcher.

Built from: nothing; no array of the table is an ingredient or a start. The programs read no input files: the
fields, the points and the CPHFs are computed from the arguments.

Program: programs/cyclic_paws_staircase.cpp (stages 1-3 and the patcher, t = 4..6, q <= 16),
programs/fuse_patch_staircase.cpp (the same program with an optional fusion to fuse_v symbols before patching, not used
here, and a patcher that runs 12 restarts in parallel instead of 6 in sequence) and programs/singer_proj_cphf.cpp
(projective cyclic CPHF, stages 1-2). They were written and run by an AI agent (Gemini) on 2026-12-12 on a 16-vCPU
cloud machine; the files are unchanged (the build line in the header of fuse_patch_staircase.cpp names the program it
was copied from). Build: `g++ -O3 -march=native -fopenmp -std=c++17 -o cyclic_paws_staircase
programs/cyclic_paws_staircase.cpp`, likewise for the other two. Arguments: `aff|proj t q d B n t1_sec min_k_save
max_ext max_patch_miss max_N_save threads out_dir seed [fuse_v]` (d | L the orbit length, B orbits so k0 = B*d
columns, n CPHF rows, t1_sec the time limit of the tabu search, files are written for k >= min_k_save and
N <= max_N_save, at most max_ext added columns while at most max_patch_miss t-sets are left to the patcher) and
`t q d B n t1_sec min_k_save threads out_dir seed` for singer_proj_cphf. Each run writes
t<t>_k<k>_v<q>__N<N>_<tag>.txt (singer_proj_cphf: no tag) for every k it reaches. programs/runs.sh lists the 21 runs (copied from the run scripts
of that day; 16 threads in waves 1c and 3, $THREADS = 12 by default in wave 4).

Reproducibility: the threads of a run search independently from seeds seed + 1000003*tid (+71) and the first or best
result in time wins, under a time limit, so a plain rerun, or a run with another thread count, gives other arrays
(of the same or of a different size). Two exact routes are given:
(1) Records. programs/records/<file>.rec.gz holds the CPHF of each array (point indices in the program's own point
list; the cyclic blocks of d columns, the deleted columns and the added columns are visible in it) and its patch rows;
`python3 programs/regen_cphf.py programs/records/<file>.rec.gz` rebuilds the array exactly (same row order) with the
expansion code of the programs. The original run kept only the arrays; the records were recovered afterwards by
splitting each array into its CPHF expansion and its patch rows, and regen_cphf.py rebuilds all 37 arrays exactly
(canonical sha256 checked).
(2) Thread replay. programs/omp-replay/omp.h replaces OpenMP by one thread whose number at each stage is read from
OMP_EMU_TIDS (first entry: the tabu search of stage 1; entry 1+e: added column e; the last entry repeats). Built as
`c++ -O3 -std=c++17 -ffp-contract=fast -I programs/omp-replay -o cyclic_paws_staircase-replay
programs/cyclic_paws_staircase.cpp` (the same for fuse_patch_staircase and singer_proj_cphf; -ffp-contract=fast is GCC's default and makes
the patcher's floating-point tie-breaks agree with the original build), the unmodified program then follows the thread
that won each stage in the original run. The thread numbers were found by trying every thread at each stage and
keeping the one whose result is in the record (the wave-4 replays only ever needed threads 0-11, and in the seed-3201
run threads 12-15 would have found better columns than the recorded ones, so wave 4 ran with 12 threads). Where a line
below gives a "replay, exact" command, that command was run on 2026-12-13 and wrote a file identical to the array
(canonical sha256), within 1-45 s; the program then goes on with further columns and can be stopped. In eight runs (seeds 102, 122, 2103, 2104, 2201, 2203, 3201
and 3202; their records have fewer than B*d cyclic columns) the tabu search ended on its time limit, so their replay
also depends on the speed of the machine (the followed thread must reach the same best state within t1_sec and not
improve on it); the other runs found a complete cyclic CPHF within a few seconds. For four arrays
(seed 1207 at k = 125, 127, 128 and seed 2201) the replay reproduces the CPHF and all added columns, but the patcher of
fuse_patch_staircase runs its 12 restarts in parallel and keeps the first equally small patch to finish, which a serial
replay cannot follow: the replay gives a different valid array of the same N (checked with ca_verify).
programs/omp-replay/patch-restart-hook.diff adds one line that runs only patch restart $EMU_PATCH_RST (`patch -o
fuse_patch_staircase-hook.cpp programs/fuse_patch_staircase.cpp programs/omp-replay/patch-restart-hook.diff`, then build
fuse_patch_staircase-hook like the replay build); with it the replay wrote these four arrays exactly (the lines below
give the restart).

The arrays, with the run that found each one:

    CA(1337; 4, 57, 4)  CA_1337_4_57_4.txt  search: `./cyclic_paws_staircase aff 4 4 7 8 5 25 57 14 40 1515 16 out 102` (its output t4_k57_v4__N1337_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=11,0,13,0,3,4,5 ./cyclic_paws_staircase-replay aff 4 4 7 8 5 25 57 14 40 1515 16 out 102`; record: `python3 programs/regen_cphf.py programs/records/CA_1337_4_57_4.rec.gz`
    CA(1355; 4, 58, 4)  CA_1355_4_58_4.txt  search: `./cyclic_paws_staircase aff 4 4 7 8 5 25 57 14 40 1515 16 out 102` (its output t4_k58_v4__N1355_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=11,0,13,0,3,4,5 ./cyclic_paws_staircase-replay aff 4 4 7 8 5 25 57 14 40 1515 16 out 102`; record: `python3 programs/regen_cphf.py programs/records/CA_1355_4_58_4.rec.gz`
    CA(1531; 4, 85, 4)  CA_1531_4_85_4.txt  search: `./cyclic_paws_staircase proj 4 4 17 5 6 25 71 15 40 1767 16 out 106` (its output t4_k85_v4__N1531_cps_pg.txt); replay, exact: `OMP_EMU_TIDS=8 ./cyclic_paws_staircase-replay proj 4 4 17 5 6 25 71 15 40 1767 16 out 106`; record: `python3 programs/regen_cphf.py programs/records/CA_1531_4_85_4.rec.gz`
    CA(1593; 4, 86, 4)  CA_1593_4_86_4.txt  search: `./cyclic_paws_staircase proj 4 4 17 5 6 15 85 26 240 1785 12 out 1103` (its output t4_k86_v4__N1593_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=3,10 ./cyclic_paws_staircase-replay proj 4 4 17 5 6 15 85 26 240 1785 12 out 1103`; record: `python3 programs/regen_cphf.py programs/records/CA_1593_4_86_4.rec.gz`
    CA(2265; 4, 33, 5)  CA_2265_4_33_5.txt  search: `./cyclic_paws_staircase aff 4 5 31 1 3 10 33 14 25 2484 16 out 201` (its output t4_k33_v5__N2265_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=0,6,0 ./cyclic_paws_staircase-replay aff 4 5 31 1 3 10 33 14 25 2484 16 out 201`; record: `python3 programs/regen_cphf.py programs/records/CA_2265_4_33_5.rec.gz`
    CA(2322; 4, 34, 5)  CA_2322_4_34_5.txt  search: `./cyclic_paws_staircase aff 4 5 31 1 3 5 33 14 150 2484 12 out 1201` (its output t4_k34_v5__N2322_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=0,11,2,0 ./cyclic_paws_staircase-replay aff 4 5 31 1 3 5 33 14 150 2484 12 out 1201`; record: `python3 programs/regen_cphf.py programs/records/CA_2322_4_34_5.rec.gz`
    CA(2497; 4, 52, 5)  CA_2497_4_52_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 4 4 30 46 22 30 3104 16 out 202` (its output t4_k52_v5__N2497_cps_pg.txt); replay, exact: `OMP_EMU_TIDS=0,0,14 ./cyclic_paws_staircase-replay proj 4 5 13 4 4 30 46 22 30 3104 16 out 202`; record: `python3 programs/regen_cphf.py programs/records/CA_2497_4_52_5.rec.gz`
    CA(2821; 4, 53, 5)  CA_2821_4_53_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 4 4 30 46 22 30 3104 16 out 202` (its output t4_k53_v5__N2821_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=0,0,14 ./cyclic_paws_staircase-replay proj 4 5 13 4 4 30 46 22 30 3104 16 out 202`; record: `python3 programs/regen_cphf.py programs/records/CA_2821_4_53_5.rec.gz`
    CA(2848; 4, 54, 5)  CA_2848_4_54_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 4 4 30 46 22 30 3104 16 out 202` (its output t4_k54_v5__N2848_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=0,0,14 ./cyclic_paws_staircase-replay proj 4 5 13 4 4 30 46 22 30 3104 16 out 202`; record: `python3 programs/regen_cphf.py programs/records/CA_2848_4_54_5.rec.gz`
    CA(3121; 4, 78, 5)  CA_3121_4_78_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 6 5 30 77 20 30 3724 16 out 205` (its output t4_k78_v5__N3121_cps_pg.txt); replay, exact: `OMP_EMU_TIDS=4,12,2 ./cyclic_paws_staircase-replay proj 4 5 13 6 5 30 77 20 30 3724 16 out 205`; record: `python3 programs/regen_cphf.py programs/records/CA_3121_4_78_5.rec.gz`
    CA(3365; 4, 79, 5)  CA_3365_4_79_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 6 5 30 77 20 30 3724 16 out 205` (its output t4_k79_v5__N3365_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=4,12,2 ./cyclic_paws_staircase-replay proj 4 5 13 6 5 30 77 20 30 3724 16 out 205`; record: `python3 programs/regen_cphf.py programs/records/CA_3365_4_79_5.rec.gz`
    CA(3380; 4, 80, 5)  CA_3380_4_80_5.txt  search: `./cyclic_paws_staircase proj 4 5 13 6 5 30 77 20 30 3724 16 out 205` (its output t4_k80_v5__N3380_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=4,12,2 ./cyclic_paws_staircase-replay proj 4 5 13 6 5 30 77 20 30 3724 16 out 205`; record: `python3 programs/regen_cphf.py programs/records/CA_3380_4_80_5.rec.gz`
    CA(3925; 4, 125, 5)  CA_3925_4_125_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k125_v5__N3925_fps_ep.txt); replay `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` gives the same CPHF and added columns and another patch of the same size (valid, same N); exact with the restart hook: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 EMU_PATCH_RST=10 ./fuse_patch_staircase-hook aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_3925_4_125_5.rec.gz`
    CA(3935; 4, 126, 5)  CA_3935_4_126_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k126_v5__N3935_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_3935_4_126_5.rec.gz`
    CA(3965; 4, 127, 5)  CA_3965_4_127_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k127_v5__N3965_fps_ep.txt); replay `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` gives the same CPHF and added columns and another patch of the same size (valid, same N); exact with the restart hook: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 EMU_PATCH_RST=8 ./fuse_patch_staircase-hook aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_3965_4_127_5.rec.gz`
    CA(3967; 4, 128, 5)  CA_3967_4_128_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k128_v5__N3967_fps_ep.txt); replay `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` gives the same CPHF and added columns and another patch of the same size (valid, same N); exact with the restart hook: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 EMU_PATCH_RST=10 ./fuse_patch_staircase-hook aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_3967_4_128_5.rec.gz`
    CA(3990; 4, 129, 5)  CA_3990_4_129_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k129_v5__N3990_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_3990_4_129_5.rec.gz`
    CA(4007; 4, 130, 5)  CA_4007_4_130_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k130_v5__N4007_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_4007_4_130_5.rec.gz`
    CA(4019; 4, 131, 5)  CA_4019_4_131_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k131_v5__N4019_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_4019_4_131_5.rec.gz`
    CA(4050; 4, 133, 5)  CA_4050_4_133_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k133_v5__N4050_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_4050_4_133_5.rec.gz`
    CA(4059; 4, 134, 5)  CA_4059_4_134_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k134_v5__N4059_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_4059_4_134_5.rec.gz`
    CA(4071; 4, 135, 5)  CA_4071_4_135_5.txt  search: `./fuse_patch_staircase aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207` (its output t4_k135_v5__N4071_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,6,3,6,0,9,0,11,2,9,4,0 ./fuse_patch_staircase-replay aff 4 5 31 4 6 20 125 32 160 4344 12 out 1207`; record: `python3 programs/regen_cphf.py programs/records/CA_4071_4_135_5.rec.gz`
    CA(11095; 4, 78, 7)  CA_11095_4_78_7.txt  search: `./cyclic_paws_staircase aff 4 7 19 4 4 25 76 18 25 11975 16 out 302` (its output t4_k78_v7__N11095_cps_ep.txt); replay, exact: `OMP_EMU_TIDS=5,4,7 ./cyclic_paws_staircase-replay aff 4 7 19 4 4 25 76 18 25 11975 16 out 302`; record: `python3 programs/regen_cphf.py programs/records/CA_11095_4_78_7.rec.gz`
    CA(26241; 4, 91, 9)  CA_26241_4_91_9.txt  search: `./singer_proj_cphf 4 9 41 3 4 15 88 16 out 122` (its output t4_k91_v9__N26241.txt); replay, exact: `OMP_EMU_TIDS=7 ./singer_proj_cphf-replay 4 9 41 3 4 15 88 16 out 122`; record: `python3 programs/regen_cphf.py programs/records/CA_26241_4_91_9.rec.gz`
    CA(29271; 4, 28, 11)  CA_29271_4_28_11.txt  search: `./fuse_patch_staircase aff 4 11 7 4 2 25 27 14 80 43790 12 out 1601` (its output t4_k28_v11__N29271_fps_ag.txt); replay, exact: `OMP_EMU_TIDS=4 ./fuse_patch_staircase-replay aff 4 11 7 4 2 25 27 14 80 43790 12 out 1601`; record: `python3 programs/regen_cphf.py programs/records/CA_29271_4_28_11.rec.gz`
    CA(81958; 4, 35, 13)  CA_81958_4_35_13.txt  search: `./fuse_patch_staircase proj 4 13 17 2 2 30 30 14 80 83472 12 out 1604` (its output t4_k35_v13__N81958_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=2,3 ./fuse_patch_staircase-replay proj 4 13 17 2 2 30 30 14 80 83472 12 out 1604`; record: `python3 programs/regen_cphf.py programs/records/CA_81958_4_35_13.rec.gz`
    CA(131056; 4, 35, 16)  CA_131056_4_35_16.txt  search: `./fuse_patch_staircase aff 4 16 7 5 2 30 35 10 60 169054 12 out 1606` (its output t4_k35_v16__N131056_fps_ag.txt); replay, exact: `OMP_EMU_TIDS=4 ./fuse_patch_staircase-replay aff 4 16 7 5 2 30 35 10 60 169054 12 out 1606`; record: `python3 programs/regen_cphf.py programs/records/CA_131056_4_35_16.rec.gz`
    CA(5386; 5, 30, 4)  CA_5386_5_30_4.txt  search: `./fuse_patch_staircase aff 5 4 5 6 5 30 29 26 140 6138 12 out 2103` (its output t5_k30_v4__N5386_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=10,8,3,9,1,11,8,2,11,3,3,4,5 ./fuse_patch_staircase-replay aff 5 4 5 6 5 30 29 26 140 6138 12 out 2103`; record: `python3 programs/regen_cphf.py programs/records/CA_5386_5_30_4.rec.gz`
    CA(6930; 5, 47, 4)  CA_6930_5_47_4.txt  search: `./fuse_patch_staircase proj 5 4 11 4 6 35 39 26 140 7156 12 out 2104` (its output t5_k47_v4__N6930_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=6,8,1,9,9,8,8,3,3,1,1,9,6,11,8,11,4,5,9,10,1,3,7,1 ./fuse_patch_staircase-replay proj 5 4 11 4 6 35 39 26 140 7156 12 out 2104`; record: `python3 programs/regen_cphf.py programs/records/CA_6930_5_47_4.rec.gz`
    CA(11046; 5, 20, 5)  CA_11046_5_20_5.txt  search: `./fuse_patch_staircase proj 5 5 11 2 3 30 20 12 100 12484 12 out 2201` (its output t5_k20_v5__N11046_fps_ep.txt); replay `OMP_EMU_TIDS=2,6,8,6 ./fuse_patch_staircase-replay proj 5 5 11 2 3 30 20 12 100 12484 12 out 2201` gives the same CPHF and added columns and another patch of the same size (valid, same N); exact with the restart hook: `OMP_EMU_TIDS=2,6,8,6 EMU_PATCH_RST=9 ./fuse_patch_staircase-hook proj 5 5 11 2 3 30 20 12 100 12484 12 out 2201`; record: `python3 programs/regen_cphf.py programs/records/CA_11046_5_20_5.rec.gz`
    CA(16804; 5, 40, 5)  CA_16804_5_40_5.txt  search: `./fuse_patch_staircase proj 5 5 11 4 5 40 40 18 140 18724 12 out 2203` (its output t5_k40_v5__N16804_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=1,10 ./fuse_patch_staircase-replay proj 5 5 11 4 5 40 40 18 140 18724 12 out 2203`; record: `python3 programs/regen_cphf.py programs/records/CA_16804_5_40_5.rec.gz`
    CA(50407; 5, 25, 7)  CA_50407_5_25_7.txt  search: `./fuse_patch_staircase aff 5 7 5 5 3 30 25 14 80 67206 12 out 2302` (its output t5_k25_v7__N50407_fps_ag.txt); replay, exact: `OMP_EMU_TIDS=7,9 ./fuse_patch_staircase-replay aff 5 7 5 5 3 30 25 14 80 67206 12 out 2302`; record: `python3 programs/regen_cphf.py programs/records/CA_50407_5_25_7.rec.gz`
    CA(61564; 5, 26, 7)  CA_61564_5_26_7.txt  search: `./fuse_patch_staircase aff 5 7 5 5 3 30 25 14 80 67206 12 out 2302` (its output t5_k26_v7__N61564_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=7,9 ./fuse_patch_staircase-replay aff 5 7 5 5 3 30 25 14 80 67206 12 out 2302`; record: `python3 programs/regen_cphf.py programs/records/CA_61564_5_26_7.rec.gz`
    CA(22283; 6, 24, 4)  CA_22283_6_24_4.txt  search: `./fuse_patch_staircase proj 6 4 13 2 5 30 22 12 80 24555 12 out 3202` (its output t6_k24_v4__N22283_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=5,11,7,9,6,3,10,9,2,8,4,11,8 ./fuse_patch_staircase-replay proj 6 4 13 2 5 30 22 12 80 24555 12 out 3202`; record: `python3 programs/regen_cphf.py programs/records/CA_22283_6_24_4.rec.gz`
    CA(23085; 6, 25, 4)  CA_23085_6_25_4.txt  search: `./fuse_patch_staircase aff 6 4 11 2 5 30 22 12 80 24555 12 out 3201` (its output t6_k25_v4__N23085_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,10,6,4,0,4,4,11,10,6,5,7,3 ./fuse_patch_staircase-replay aff 6 4 11 2 5 30 22 12 80 24555 12 out 3201`; record: `python3 programs/regen_cphf.py programs/records/CA_23085_6_25_4.rec.gz`
    CA(23900; 6, 26, 4)  CA_23900_6_26_4.txt  search: `./fuse_patch_staircase aff 6 4 11 2 5 30 22 12 80 24555 12 out 3201` (its output t6_k26_v4__N23900_fps_ep.txt); replay, exact: `OMP_EMU_TIDS=8,10,6,4,0,4,4,11,10,6,5,7,3 ./fuse_patch_staircase-replay aff 6 4 11 2 5 30 22 12 80 24555 12 out 3201`; record: `python3 programs/regen_cphf.py programs/records/CA_23900_6_26_4.rec.gz`
    CA(62485; 6, 22, 5)  CA_62485_6_22_5.txt  search: `./fuse_patch_staircase aff 6 5 11 2 4 35 22 10 60 74984 12 out 3303` (its output t6_k22_v5__N62485_fps_ag.txt); replay, exact: `OMP_EMU_TIDS=2 ./fuse_patch_staircase-replay aff 6 5 11 2 4 35 22 10 60 74984 12 out 3303`; record: `python3 programs/regen_cphf.py programs/records/CA_62485_6_22_5.rec.gz`

AI tools used: yes
