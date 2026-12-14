#!/usr/bin/env bash
set -e
BIN=./fps_v2
BND=bounds.txt
OUT=stage/w2a
mkdir -p "$OUT" cphf
echo "=== WAVE 2A (HIGH-v t=4, t=5 v=7/6, & t=6 MONSTERS) START $(TZ=America/Los_Angeles date) ==="

# 1. t=4 v=11 & v=10 (aff d=7 B=4 solved in 0.38s! Push B=4,5,6 -> k=28..47! pypy 3..30s!)
$BIN aff 4 11 7 4 2 10 28 20 350 43790 16 "$OUT" --vlist 11,10 --comp 4.0 --bounds "$BND" --margin 1200 --seed 6301 --tag w2a_t4v11b4
$BIN aff 4 11 7 5 2 35 28 18 350 43790 16 "$OUT" --vlist 11,10 --comp 4.0 --bounds "$BND" --margin 1200 --seed 6310 --tag w2a_t4v11b5
$BIN aff 4 11 7 6 2 35 28 16 350 43790 16 "$OUT" --vlist 11,10 --comp 3.5 --bounds "$BND" --margin 1200 --seed 6311 --tag w2a_t4v11b6

# 2. t=4 v=13 & v=12 (proj d=17 B=2 solved in 1.43s! Push B=2,3 -> k=34..51! pypy 9..70s!)
$BIN proj 4 13 17 2 2 15 34 18 250 85500 16 "$OUT" --vlist 13,12 --comp 4.5 --bounds "$BND" --margin 1500 --seed 6401 --tag w2a_t4v13b2
$BIN proj 4 13 17 3 2 35 34 16 250 85500 16 "$OUT" --vlist 13,12 --comp 4.0 --bounds "$BND" --margin 1500 --seed 6410 --tag w2a_t4v13b3

# 3. t=4 v=16, 15, 14 (aff d=7 B=5 solved in 1.58s! Push B=5,6,7 -> k=35..50! pypy 20..120s!)
$BIN aff 4 16 7 5 2 15 35 16 200 192495 16 "$OUT" --vlist 16,15,14 --comp 4.0 --bounds "$BND" --margin 2000 --seed 6501 --tag w2a_t4v16b5
$BIN aff 4 16 7 6 2 35 35 14 200 192495 16 "$OUT" --vlist 16,15,14 --comp 3.5 --bounds "$BND" --margin 2000 --seed 6510 --tag w2a_t4v16b6
$BIN aff 4 16 7 7 2 35 35 12 200 192495 16 "$OUT" --vlist 16,15,14 --comp 3.5 --bounds "$BND" --margin 2000 --seed 6511 --tag w2a_t4v16b7

# 4. t=4 v=17 (COMPLETELY UNTOUCHED! 0 baseline! pypy 22..150s!)
$BIN proj 4 17 29 1 2 15 34 15 150 245632 16 "$OUT" --vlist 17 --comp 3.5 --bounds "$BND" --margin 2500 --seed 6601 --tag w2a_t4v17d29
$BIN proj 4 17 20 2 2 30 34 14 150 245632 16 "$OUT" --vlist 17 --comp 3.5 --bounds "$BND" --margin 2500 --seed 6602 --tag w2a_t4v17d20
$BIN proj 4 17 29 2 2 30 34 14 150 245632 16 "$OUT" --vlist 17 --comp 3.5 --bounds "$BND" --margin 2500 --seed 6603 --tag w2a_t4v17b2

# 5. t=5 v=7 & v=6 (aff d=5 SUBFIELD-FREE! v=6 UNTOUCHED, v=7 only 2 baseline! pypy 1..84s!)
$BIN aff 5 7 5 4 2 20 17 12 250 50370 16 "$OUT" --vlist 7,6 --comp 3.5 --bounds "$BND" --margin 2000 --seed 6201 --tag w2a_t5v7n2
$BIN aff 5 7 5 5 3 25 25 14 250 67206 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 2000 --seed 6202 --tag w2a_t5v7n3b5
$BIN aff 5 7 5 6 3 35 25 14 250 67206 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 2000 --seed 6210 --tag w2a_t5v7n3b6
$BIN aff 5 7 5 8 4 35 37 6 120 81612 16 "$OUT" --vlist 7,6 --comp 2.5 --bounds "$BND" --margin 1500 --seed 6212 --tag w2a_t5v7n4

# 6. t=6 v=3 (SUPER FAST VERIFY 0.5..140s! Untouched k=24..41 + tighten k=18..23!)
$BIN proj 6 3 7 3 4 20 16 10 140 3649 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 120 --seed 3102 --tag w2a_t6v3n4
$BIN aff 6 3 11 2 5 25 18 12 180 4679 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 120 --seed 3103 --tag w2a_t6v3n5
$BIN proj 6 3 7 4 6 25 22 14 220 5084 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 120 --seed 3104 --tag w2a_t6v3n6
$BIN aff 6 3 11 3 7 25 28 14 240 5810 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 120 --seed 3105 --tag w2a_t6v3n7

# 7. t=6 v=4 (Tighten k=19..26 + UNTOUCHED k=27..33!)
$BIN proj 6 4 13 2 4 25 19 10 150 20463 16 "$OUT" --vlist 4 --comp 4.0 --bounds "$BND" --margin 400 --seed 3200 --tag w2a_t6v4n4
$BIN proj 6 4 13 2 5 25 22 12 180 24555 16 "$OUT" --vlist 4 --comp 4.0 --bounds "$BND" --margin 400 --seed 3202 --tag w2a_t6v4n5
$BIN proj 6 4 13 2 6 25 27 14 200 28931 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 400 --seed 3203 --tag w2a_t6v4n6
$BIN aff 6 4 31 1 6 18 27 12 180 28931 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 400 --seed 3204 --tag w2a_t6v4n6a

# 8. t=6 v=5 (pypy 0.2..16s! Untouched k=13..15, 19..21 + tighten k=17..18!)
$BIN proj 6 5 7 2 2 20 13 8 100 46824 16 "$OUT" --vlist 5 --comp 3.0 --bounds "$BND" --margin 1000 --seed 3301 --tag w2a_t6v5n2
$BIN proj 6 5 7 3 3 25 17 10 120 62484 16 "$OUT" --vlist 5 --comp 4.0 --bounds "$BND" --margin 1200 --seed 3302 --tag w2a_t6v5n3
$BIN aff 6 5 11 2 3 30 17 10 120 62484 16 "$OUT" --vlist 5 --comp 4.0 --bounds "$BND" --margin 1200 --seed 6610 --tag w2a_t6v5n3a

echo "=== WAVE 2A DONE $(TZ=America/Los_Angeles date) ==="
