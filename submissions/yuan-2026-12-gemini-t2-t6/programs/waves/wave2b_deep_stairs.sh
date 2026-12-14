#!/usr/bin/env bash
set -e
BIN=./fps_v2
BND=bounds.txt
OUT=stage/w2b
mkdir -p "$OUT"
echo "=== WAVE 2B (DEEP STAIRCASES t=4 v=3,4,5,6,7 & t=5 v=3,4,5) START $(TZ=America/Los_Angeles date) ==="

# 1. t=4 v=3 (SUPER FAST VERIFY 0.2..5s! UNTOUCHED above k=53!)
$BIN proj 4 3 5 11 6 15 54 18 300 548 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 30 --seed 1001 --tag w2b_t4v3n6a
$BIN proj 4 3 10 6 6 15 54 18 300 548 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 30 --seed 1002 --tag w2b_t4v3n6b
$BIN proj 4 3 10 7 7 20 66 25 450 626 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 30 --seed 1005 --tag w2b_t4v3n7
$BIN proj 4 3 10 10 8 25 101 25 450 704 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 30 --seed 1008 --tag w2b_t4v3n8

# 2. t=4 v=4 DEEP EXTENSIONS (Wave 1B had 67..82 rows of headroom left when max_ext ended!)
$BIN aff 4 4 7 5 4 8 36 22 600 1263 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 50 --seed 1101 --tag w2b_t4v4n4
$BIN aff 4 4 7 8 5 15 57 22 650 1515 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 50 --seed 1102 --tag w2b_t4v4n5
$BIN proj 4 4 17 5 6 15 86 28 800 1785 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 50 --seed 102 --tag w2b_t4v4n6
$BIN proj 4 4 17 7 7 55 109 28 600 1847 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 50 --seed 6703 --tag w2b_t4v4n7

# 3. t=4 v=5 PROVEN SEEDS + DEEP EXTENSIONS (k=53..74, k=79..110, k=125..160!)
$BIN proj 4 5 13 4 4 20 53 24 700 3104 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 120 --seed 105 --tag w2b_t4v5n4
$BIN proj 4 5 13 6 5 20 79 34 850 3724 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 120 --seed 106 --tag w2b_t4v5n5
$BIN aff 4 5 31 4 6 12 125 36 900 4344 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 150 --seed 1207 --tag w2b_t4v5n6

# 4. t=4 v=6 & v=7 DEEP EXTENSIONS (Wave 1B stopped at k=61 due to max_patch_miss=380 -> raise to 1200!)
$BIN proj 4 7 25 2 3 8 51 24 1200 9582 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 350 --seed 6101 --tag w2b_t4v7n3
$BIN proj 4 7 25 4 4 30 77 20 900 11976 16 "$OUT" --vlist 7,6 --comp 4.0 --bounds "$BND" --margin 350 --seed 6103 --tag w2b_t4v7n4

# 5. t=5 v=4 PROVEN DIVISORS WITH max_ext=30 (Round 1 won 19 records here!)
$BIN proj 5 4 11 2 4 22 23 20 260 5103 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --seed 2101 --tag w2b_t5v4n4
$BIN proj 5 4 11 3 5 25 29 24 320 6123 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --seed 2102 --tag w2b_t5v4n5
$BIN proj 5 4 11 4 6 30 38 24 320 7143 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --seed 2104 --tag w2b_t5v4n6
$BIN proj 5 4 11 5 7 30 50 22 300 8163 16 "$OUT" --vlist 4 --comp 3.5 --bounds "$BND" --margin 150 --seed 2105 --tag w2b_t5v4n7

# 6. t=5 v=5 PROVEN DIVISORS (proj d=11 B=2,3,4,6!)
$BIN proj 5 5 11 2 3 30 20 14 200 12484 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --seed 6221 --tag w2b_t5v5n3
$BIN proj 5 5 11 3 4 30 28 16 250 15604 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --seed 6222 --tag w2b_t5v5n4
$BIN proj 5 5 11 4 5 30 40 16 250 18724 16 "$OUT" --vlist 5 --comp 3.5 --bounds "$BND" --margin 350 --seed 6223 --tag w2b_t5v5n5

# 7. t=5 v=3 PROVEN HIGHER-B (proj d=11 B=3,4,5,6 with max_ext=22!)
$BIN proj 5 3 11 3 5 18 26 16 300 1487 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --seed 6002 --tag w2b_t5v3n5
$BIN proj 5 3 11 4 6 22 31 18 350 1685 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --seed 6003 --tag w2b_t5v3n6
$BIN proj 5 3 11 5 7 25 38 20 350 1933 16 "$OUT" --vlist 3 --comp 3.0 --bounds "$BND" --margin 80 --seed 6004 --tag w2b_t5v3n7

echo "=== WAVE 2B DONE $(TZ=America/Los_Angeles date) ==="

# 8. Fixed t=4 v=17 (min_k_save=38 skips k=34..37 so it sweeps UNTOUCHED k=38..48! pypy 55..150s!)
$BIN proj 4 17 29 1 2 10 38 22 180 245632 16 "$OUT" --vlist 17 --comp 3.5 --bounds "$BND" --margin 2500 --seed 6601 --tag w2b_t4v17d29
$BIN proj 4 17 29 2 2 25 38 20 180 245632 16 "$OUT" --vlist 17 --comp 3.5 --bounds "$BND" --margin 2500 --seed 6603 --tag w2b_t4v17b2

# 9. t=6 v=4 n=5 (w2a hit k=24 @ 21921 -362! extend deeper to k=25..26) & t=6 v=5 n=3 (extend to k=19..21!)
$BIN proj 6 4 13 2 5 25 23 18 260 24555 16 "$OUT" --vlist 4 --comp 4.0 --bounds "$BND" --margin 500 --seed 3209 --tag w2b_t6v4n5
$BIN proj 6 5 7 3 3 25 17 12 200 62484 16 "$OUT" --vlist 5 --comp 4.0 --bounds "$BND" --margin 1500 --seed 3309 --tag w2b_t6v5n3
# 10. t=6 v=3 n=6,7 (fast 7..60s verify! UNTOUCHED k=24..35!)
$BIN proj 6 3 7 4 6 25 24 16 320 5084 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 150 --seed 3114 --tag w2b_t6v3n6
$BIN aff 6 3 11 3 6 25 24 16 320 5084 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 150 --seed 3116 --tag w2b_t6v3n6a
$BIN aff 6 3 11 3 7 25 29 18 350 5810 16 "$OUT" --vlist 3 --comp 3.5 --bounds "$BND" --margin 150 --seed 3117 --tag w2b_t6v3n7
echo "=== WAVE 2B ALL DONE $(TZ=America/Los_Angeles date) ==="
