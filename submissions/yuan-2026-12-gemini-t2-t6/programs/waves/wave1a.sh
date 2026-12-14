#!/usr/bin/env bash
set -e
BIN=./fps_v2
BND=bounds.txt
OUT=stage/w1a
mkdir -p "$OUT" cphf
echo "=== WAVE 1A (100% SUBFIELD-FREE) START $(TZ=America/Los_Angeles date) ==="

# 1. t=5 v=8 (UNTOUCHED! 0 baseline, pypy 3..160s) - CLEAN AG d=13, PG d=31!
$BIN aff 5 8 13 2 2 15 19 10 90 98287 16 "$OUT" --vlist 8 --comp 2.5 --bounds "$BND" --margin 2000 --tag w1_t5v8n2
$BIN proj 5 8 31 1 3 12 28 12 100 131068 16 "$OUT" --vlist 8 --comp 2.5 --bounds "$BND" --margin 2000 --tag w1_t5v8n3pg
$BIN aff 5 8 13 3 3 18 28 12 100 131068 16 "$OUT" --vlist 8 --comp 2.5 --bounds "$BND" --margin 2000 --tag w1_t5v8n3ag
$BIN aff 5 8 65 1 4 15 37 2 40 131068 16 "$OUT" --vlist 8 --comp 1.5 --bounds "$BND" --margin 500 --tag w1_t5v8n4

# 2. t=5 v=9 (UNTOUCHED! 0 baseline, pypy 15..180s) - CLEAN PG d=11, AG d=41!
$BIN proj 5 9 11 2 2 15 21 11 90 177128 16 "$OUT" --vlist 9 --comp 2.5 --bounds "$BND" --margin 2500 --tag w1_t5v9n2
$BIN proj 5 9 11 3 3 18 31 10 90 236192 16 "$OUT" --vlist 9 --comp 2.5 --bounds "$BND" --margin 2500 --tag w1_t5v9n3pg
$BIN aff 5 9 41 1 3 15 31 10 90 236192 16 "$OUT" --vlist 9 --comp 2.5 --bounds "$BND" --margin 2500 --tag w1_t5v9n3ag

# 3. t=5 v=7 & v=6 (v=6 UNTOUCHED, v=7 only 2 baseline!) - CLEAN AG d=25, d=10!
$BIN aff 5 7 10 2 2 12 17 10 100 50370 16 "$OUT" --vlist 7,6 --comp 3.0 --bounds "$BND" --margin 2000 --tag w1_t5v7n2
$BIN aff 5 7 25 1 3 12 25 14 140 67206 16 "$OUT" --vlist 7,6 --comp 3.5 --bounds "$BND" --margin 2000 --save-cphf cphf/t5_q7_n3.cphf --tag w1_t5v7n3
$BIN aff 5 7 25 2 4 18 37 3 40 67224 16 "$OUT" --vlist 7,6 --comp 2.0 --bounds "$BND" --margin 500 --tag w1_t5v7n4

# 4. t=5 v=3 (only 2 baseline! super fast verify 0.3..70s) - CLEAN PG d=11!
$BIN proj 5 3 11 2 4 12 19 8 150 1237 16 "$OUT" --vlist 3 --comp 2.5 --bounds "$BND" --margin 100 --tag w1_t5v3n4
$BIN proj 5 3 11 3 5 15 26 8 180 1487 16 "$OUT" --vlist 3 --comp 2.5 --bounds "$BND" --margin 100 --tag w1_t5v3n5
$BIN proj 5 3 11 3 6 15 31 10 220 1685 16 "$OUT" --vlist 3 --comp 2.5 --bounds "$BND" --margin 100 --tag w1_t5v3n6
$BIN proj 5 3 11 4 7 20 38 15 250 1933 16 "$OUT" --vlist 3 --comp 2.5 --bounds "$BND" --margin 100 --tag w1_t5v3n7
$BIN proj 5 3 11 5 8 25 51 16 250 2165 16 "$OUT" --vlist 3 --comp 2.5 --bounds "$BND" --margin 100 --tag w1_t5v3n8

# 5. t=5 v=5 (huge gaps k=15..45) - CLEAN AG d=13, PG d=11!
$BIN proj 5 5 11 2 2 10 15 6 80 9364 16 "$OUT" --vlist 5 --comp 2.5 --bounds "$BND" --margin 500 --tag w1_t5v5n2
$BIN aff 5 5 13 2 3 15 20 10 150 12484 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 600 --tag w1_t5v5n3
$BIN proj 5 5 11 3 4 15 27 12 180 15604 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 600 --tag w1_t5v5n4
$BIN aff 5 5 13 3 5 20 39 10 150 18724 16 "$OUT" --vlist 5 --comp 3.0 --bounds "$BND" --margin 600 --tag w1_t5v5n5

# 6. t=4 v=7 & v=6 (AG d=19 B=3 N_base=7189 -12 vs PG! Deep comp=4.0s!)
$BIN aff 4 7 19 3 3 20 50 18 350 9582 16 "$OUT" --vlist 7,6 --comp 4.5 --bounds "$BND" --margin 500 --save-cphf cphf/t4_q7_n3.cphf --tag w1_t4v7n3ag
$BIN proj 4 7 25 2 3 8 50 18 350 9582 16 "$OUT" --vlist 7,6 --comp 4.5 --bounds "$BND" --margin 500 --tag w1_t4v7n3pg
$BIN aff 4 7 19 4 4 20 76 18 350 11976 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 500 --tag w1_t4v7n4ag

# 7. t=4 v=8 (HUGE untouched gaps! n=2 k=22..33, n=3 k=75..100 < 16384 pypy!)
$BIN proj 4 8 13 2 2 10 22 14 140 12159 16 "$OUT" --vlist 8 --comp 3.5 --bounds "$BND" --margin 800 --tag w1_t4v8n2
$BIN aff 4 8 73 1 3 10 74 28 500 16383 16 "$OUT" --vlist 8 --comp 4.0 --bounds "$BND" --margin 800 --save-cphf cphf/t4_q8_n3.cphf --tag w1_t4v8n3
$BIN proj 4 8 65 2 4 20 75 5 100 19161 16 "$OUT" --vlist 8 --comp 2.0 --bounds "$BND" --margin 500 --tag w1_t4v8n4

# 8. t=4 v=9 (HUGE untouched gaps! n=2 k=24..37, n=3 k=50..75, n=4 AG d=91 @ 26217 < 26241!)
$BIN aff 4 9 13 2 2 12 24 16 140 19520 16 "$OUT" --vlist 9 --comp 3.5 --bounds "$BND" --margin 800 --tag w1_t4v9n2
$BIN aff 4 9 13 4 3 20 50 28 400 26072 16 "$OUT" --vlist 9 --comp 4.0 --bounds "$BND" --margin 800 --save-cphf cphf/t4_q9_n3.cphf --tag w1_t4v9n3
$BIN aff 4 9 91 1 4 20 88 2 40 26240 16 "$OUT" --vlist 9 --comp 2.0 --bounds "$BND" --margin 400 --tag w1_t4v9n4

echo "=== WAVE 1A DONE $(TZ=America/Los_Angeles date) ==="
