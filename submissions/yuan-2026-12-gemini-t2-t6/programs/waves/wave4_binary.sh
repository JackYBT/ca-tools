#!/usr/bin/env bash
set -e
BIN=./bin_orbit_t78910
OUT=stage/w4_bin
mkdir -p "$OUT"
echo "=== WAVE 4 (BINARY t=6, 7, 8, 9, 10) START $(TZ=America/Los_Angeles date) ==="

# t=6 v=2 (0.1..2s verify! COMPLETELY UNTOUCHED!)
$BIN 6 22 309 10 16 "$OUT" --cands 400 --patch-thr 160 --tag w4_t6k22
$BIN 6 23 346 10 16 "$OUT" --cands 400 --patch-thr 180 --tag w4_t6k23
$BIN 6 24 357 10 16 "$OUT" --cands 400 --patch-thr 180 --tag w4_t6k24
$BIN 6 25 371 12 16 "$OUT" --cands 350 --patch-thr 200 --tag w4_t6k25
$BIN 6 26 381 12 16 "$OUT" --cands 350 --patch-thr 200 --tag w4_t6k26
$BIN 6 27 400 12 16 "$OUT" --cands 300 --patch-thr 220 --tag w4_t6k27
$BIN 6 28 405 12 16 "$OUT" --cands 300 --patch-thr 220 --tag w4_t6k28
$BIN 6 29 420 12 16 "$OUT" --cands 250 --patch-thr 220 --tag w4_t6k29
$BIN 6 30 436 14 16 "$OUT" --cands 250 --patch-thr 240 --tag w4_t6k30
$BIN 6 31 436 14 16 "$OUT" --cands 220 --patch-thr 240 --tag w4_t6k31
$BIN 6 32 457 14 16 "$OUT" --cands 200 --patch-thr 240 --tag w4_t6k32

# t=7 v=2 (0.3..15s verify!)
$BIN 7 19 580 12 16 "$OUT" --cands 400 --patch-thr 180 --tag w4_t7k19
$BIN 7 20 680 15 16 "$OUT" --cands 400 --patch-thr 220 --tag w4_t7k20
$BIN 7 21 714 15 16 "$OUT" --cands 400 --patch-thr 220 --tag w4_t7k21
$BIN 7 22 778 15 16 "$OUT" --cands 350 --patch-thr 250 --tag w4_t7k22
$BIN 7 23 828 15 16 "$OUT" --cands 350 --patch-thr 250 --tag w4_t7k23
$BIN 7 24 864 15 16 "$OUT" --cands 300 --patch-thr 280 --tag w4_t7k24
$BIN 7 25 900 18 16 "$OUT" --cands 300 --patch-thr 280 --tag w4_t7k25
$BIN 7 26 934 18 16 "$OUT" --cands 250 --patch-thr 280 --tag w4_t7k26

# t=8 v=2 (0.2..20s verify!)
$BIN 8 17 1156 15 16 "$OUT" --cands 400 --patch-thr 220 --tag w4_t8k17
$BIN 8 18 1296 15 16 "$OUT" --cands 400 --patch-thr 250 --tag w4_t8k18
$BIN 8 19 1368 15 16 "$OUT" --cands 350 --patch-thr 250 --tag w4_t8k19
$BIN 8 20 1565 18 16 "$OUT" --cands 350 --patch-thr 280 --tag w4_t8k20
$BIN 8 21 1703 18 16 "$OUT" --cands 300 --patch-thr 280 --tag w4_t8k21
$BIN 8 22 1810 18 16 "$OUT" --cands 250 --patch-thr 300 --tag w4_t8k22
$BIN 8 23 1872 18 16 "$OUT" --cands 250 --patch-thr 300 --tag w4_t8k23
$BIN 8 24 1872 20 16 "$OUT" --cands 200 --patch-thr 300 --tag w4_t8k24

# t=9 v=2 (COMPLETELY UNTOUCHED! 0 baseline! 0.5..25s verify!)
$BIN 9 17 2539 18 16 "$OUT" --cands 400 --patch-thr 250 --tag w4_t9k17
$BIN 9 18 2868 18 16 "$OUT" --cands 350 --patch-thr 280 --tag w4_t9k18
$BIN 9 19 3231 20 16 "$OUT" --cands 300 --patch-thr 300 --tag w4_t9k19
$BIN 9 20 3517 22 16 "$OUT" --cands 250 --patch-thr 300 --tag w4_t9k20
$BIN 9 21 3793 22 16 "$OUT" --cands 200 --patch-thr 300 --tag w4_t9k21
$BIN 9 22 4117 25 16 "$OUT" --cands 160 --patch-thr 300 --tag w4_t9k22
$BIN 9 23 4189 25 16 "$OUT" --cands 140 --patch-thr 300 --tag w4_t9k23

# t=10 v=2 (COMPLETELY UNTOUCHED! 0 baseline! 0.5..35s verify!)
$BIN 10 16 4224 20 16 "$OUT" --cands 400 --patch-thr 250 --tag w4_t10k16
$BIN 10 17 4897 22 16 "$OUT" --cands 350 --patch-thr 280 --tag w4_t10k17
$BIN 10 18 5664 25 16 "$OUT" --cands 300 --patch-thr 300 --tag w4_t10k18
$BIN 10 19 6232 25 16 "$OUT" --cands 220 --patch-thr 300 --tag w4_t10k19
$BIN 10 20 7050 28 16 "$OUT" --cands 160 --patch-thr 300 --tag w4_t10k20

echo "=== WAVE 4 DONE $(TZ=America/Los_Angeles date) ==="
