#!/usr/bin/env bash
set -e
BIN=./fps_v2
BND=bounds.txt
OUT=stage/w1b
mkdir -p "$OUT" cphf
echo "=== WAVE 1B (HIGH-YIELD FAST GOLDMINES) START $(TZ=America/Los_Angeles date) ==="

# 1. t=4 v=7 & v=6 (proven 6 records in 14s! Now deep comp=4.0s + AG N=7189!)
$BIN aff 4 7 19 3 3 15 50 18 380 9582 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 350 --save-cphf cphf/t4_q7_n3.cphf --tag w1b_t4v7n3ag
$BIN proj 4 7 25 2 3 8 50 18 380 9582 16 "$OUT" --vlist 7,6 --comp 4.5 --bounds "$BND" --margin 350 --tag w1b_t4v7n3pg
$BIN aff 4 7 19 4 4 15 76 18 350 11976 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 350 --tag w1b_t4v7n4ag

# 2. t=4 v=8 (HUGE UNTOUCHED k=75..100 < 16384 pypy fast path!)
$BIN aff 4 8 73 1 3 10 74 28 500 16383 16 "$OUT" --vlist 8 --comp 4.0 --bounds "$BND" --margin 500 --save-cphf cphf/t4_q8_n3.cphf --tag w1b_t4v8n3
$BIN proj 4 8 13 2 2 10 22 14 140 12159 16 "$OUT" --vlist 8 --comp 3.0 --bounds "$BND" --margin 500 --tag w1b_t4v8n2

# 3. t=4 v=9 (HUGE UNTOUCHED k=56..75 + pure AG n=4 k=91 @ 26217 < 26241!)
$BIN aff 4 9 13 4 3 18 50 28 400 26072 16 "$OUT" --vlist 9 --comp 4.0 --bounds "$BND" --margin 600 --save-cphf cphf/t4_q9_n3.cphf --tag w1b_t4v9n3
$BIN aff 4 9 91 1 4 18 88 2 40 26240 16 "$OUT" --vlist 9 --comp 2.0 --bounds "$BND" --margin 400 --tag w1b_t4v9n4

# 4. t=4 v=4 (ultra-fast verify! re-tighten ALL 40 Round-1 records + untouched k=111..128!)
$BIN aff 4 4 7 5 4 10 36 10 220 1263 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 60 --tag w1b_t4v4n4
$BIN aff 4 4 7 8 5 12 57 12 260 1515 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 60 --tag w1b_t4v4n5
$BIN proj 4 4 17 5 6 12 86 22 450 1785 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 60 --tag w1b_t4v4n6
$BIN proj 4 4 17 7 7 20 111 20 450 1847 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 60 --tag w1b_t4v4n7

# 5. t=4 v=5 (re-tighten ALL 36 Round-1 records + untouched k=136..142!)
$BIN proj 4 5 13 4 4 12 53 8 200 3064 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 120 --tag w1b_t4v5n4
$BIN proj 4 5 13 6 5 15 79 20 450 3724 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 120 --tag w1b_t4v5n5
$BIN aff 4 5 31 4 6 20 125 18 450 4344 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 150 --tag w1b_t4v5n6

# 6. t=5 v=3 (ONLY 2 baseline hits! super-fast verify 0.3..70s!)
$BIN proj 5 3 11 3 5 12 26 8 180 1487 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --tag w1b_t5v3n5
$BIN proj 5 3 11 3 6 12 31 10 220 1685 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --tag w1b_t5v3n6
$BIN proj 5 3 11 4 7 15 38 15 260 1933 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --tag w1b_t5v3n7
$BIN proj 5 3 11 5 8 20 51 16 260 2165 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --tag w1b_t5v3n8

# 7. t=5 v=4 (re-tighten k=23..47 + untouched k=38..41, 44, 48..55!)
$BIN proj 5 4 11 2 4 10 23 7 180 5103 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --tag w1b_t5v4n4
$BIN aff 5 4 17 2 5 15 29 10 260 6123 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --tag w1b_t5v4n5
$BIN proj 5 4 11 4 6 18 38 12 300 7143 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --tag w1b_t5v4n6
$BIN aff 5 4 17 3 7 20 50 12 300 8163 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --tag w1b_t5v4n7

# 8. t=5 v=5 (re-tighten + untouched k=21, 23..27, 30..35, 41..46!)
$BIN aff 5 5 13 2 3 12 20 10 180 12484 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --tag w1b_t5v5n3
$BIN proj 5 5 11 3 4 15 27 12 220 15604 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --tag w1b_t5v5n4
$BIN aff 5 5 13 3 5 18 39 10 200 18724 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --tag w1b_t5v5n5

# 9. t=5 v=7 & v=6 (n=3 k=25..36! pypy 9..84s!)
$BIN aff 5 7 25 1 3 12 25 14 140 67206 16 "$OUT" --vlist 7,6 --comp 3.5 --bounds "$BND" --margin 1000 --save-cphf cphf/t5_q7_n3.cphf --tag w1b_t5v7n3

echo "=== WAVE 1B DONE $(TZ=America/Los_Angeles date) ==="
