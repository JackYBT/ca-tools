# How this array was built

Construction: simulated annealing (M. B. Cohen, P. B. Gibbons, W. B. Mugridge and C. J. Colbourn, Constructing test
suites for interaction testing, ICSE 2003) from a random start, with row deletion: each move picks a random
uncovered t-tuple and sets one cell of a random row to cover it (Metropolis acceptance on the number of uncovered
tuples, geometric cooling with reheating); whenever no tuple is left uncovered the array is written, the row that
covers the fewest tuples on its own is deleted and the search continues with N - 1 rows. The best state is
restored at each reheat (option restore = 1).

Built from: nothing (random start; no array of the table is an ingredient or a start).

Program: programs/casa.c (C, written and run by an AI agent, Claude (Anthropic), on 2026-12-12).
Build: `cc -O3 -o casa programs/casa.c -lm`. Arguments: `casa t v k N base fix seed seconds out_prefix T0 Tmin alpha
cand stopN pmove k0 N0 pg restore` (base = - for a random start; seed = the random seed; the run stops after
`seconds` or after writing an array with N - 1 <= stopN; writes out_prefix_N.txt, one row per line as a string of
digits, for every N it reaches).
The array of this folder came from this run (one thread, on a cloud machine):

    casa 8 2 15 1023 - 0 SEED 3000 t8_k15_v2 0.5 0.05 0.99999 1 0 0 0 0 0 1

which wrote t8_k15_v2_1023.txt and then t8_k15_v2_1022.txt, the submitted CA(1022; 8, 15, 2). Its seed was drawn
from the shell's $RANDOM and was not recorded, so this exact array cannot be regenerated. The program is
deterministic for a given seed (the cooling schedule counts moves; only the stop is timed). With seed 1:

    cc -O3 -o casa programs/casa.c -lm
    ./casa 8 2 15 1023 - 0 1 3600 s1 0.5 0.05 0.99999 1 1021 0 0 0 0 1
    sed 's/./& /g; s/ $//' s1_1022.txt > CA_1022_8_15_2_seed1.txt

writes a different CA(1022; 8, 15, 2) (canonical sha256
af79cb2fea74d13dc40df96f3039ef998e62da808482580df2014d64ee4fd0fa) after about 46 minutes on one core; we ran it
twice on 2026-12-13 and got the identical file both times, and ca_verify verified it (all 6435 column 8-sets cover all
256 tuples). stopN = 1021 only ends the run after the 1022-row array is written; it does not change the search
before that. The original run used the same program (built with gcc -O3 -march=native on Linux x86-64); a build
with a different compiler or math library could in principle take a different path from seed 1.

AI tools used: yes
