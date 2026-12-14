#!/usr/bin/env bash
set -e
BIN=./bin_orbit_t78910
OUT=stage/w4_bin
mkdir -p "$OUT"
echo "=== WAVE 4B (BINARY EXPANSION t=7, 8, 9, 10) START $(TZ=America/Los_Angeles date) ==="

# t=7 v=2 k=27..29 (eff=934, 2..5s verify!)
$BIN 7 27 934 20 16 "$OUT" --cands 200 --patch-thr 280 --tag w4b_t7k27
$BIN 7 28 934 22 16 "$OUT" --cands 180 --patch-thr 280 --tag w4b_t7k28
$BIN 7 29 934 22 16 "$OUT" --cands 160 --patch-thr 280 --tag w4b_t7k29

# t=8 v=2 k=25..33 (11..200s verify! HUGE JUMP at k=32 @ 2688!)
$BIN 8 25 1950 22 16 "$OUT" --cands 180 --patch-thr 320 --tag w4b_t8k25
$BIN 8 26 2080 25 16 "$OUT" --cands 150 --patch-thr 320 --tag w4b_t8k26
$BIN 8 27 2160 25 16 "$OUT" --cands 120 --patch-thr 320 --tag w4b_t8k27
$BIN 8 28 2240 28 16 "$OUT" --cands 100 --patch-thr 340 --tag w4b_t8k28
$BIN 8 29 2263 28 16 "$OUT" --cands 80  --patch-thr 340 --tag w4b_t8k29
$BIN 8 32 2688 35 16 "$OUT" --cands 60  --patch-thr 360 --tag w4b_t8k32
$BIN 8 33 2772 35 16 "$OUT" --cands 50  --patch-thr 360 --tag w4b_t8k33

# t=9 v=2 k=23..27 (35..220s verify! HUGE -500+ row gains!)
$BIN 9 23 4189 45 16 "$OUT" --cands 80  --patch-thr 350 --tag w4b_t9k23
$BIN 9 24 4526 50 16 "$OUT" --cands 60  --patch-thr 380 --tag w4b_t9k24
$BIN 9 25 4526 55 16 "$OUT" --cands 50  --patch-thr 380 --tag w4b_t9k25

# t=10 v=2 k=21..23 (55..220s verify! HUGE -500+ row gains!)
$BIN 10 21 7680 45 16 "$OUT" --cands 100 --patch-thr 380 --tag w4b_t10k21
$BIN 10 22 8497 50 16 "$OUT" --cands 75  --patch-thr 400 --tag w4b_t10k22
$BIN 10 23 9222 55 16 "$OUT" --cands 55  --patch-thr 400 --tag w4b_t10k23

echo "=== WAVE 4B DONE $(TZ=America/Los_Angeles date) ==="
