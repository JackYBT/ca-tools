#!/bin/sh
# The search runs that produced the 37 arrays of this folder, copied from the run scripts of the
# 2026-12-12 run (wave 1c, wave 3 and wave 4); only the working directory and output folder are generic here.
# Build (OpenMP; any g++ or clang with OpenMP):
#   g++ -O3 -march=native -fopenmp -std=c++17 -o cyclic_paws_staircase programs/cyclic_paws_staircase.cpp
#   g++ -O3 -march=native -fopenmp -std=c++17 -o fuse_patch_staircase  programs/fuse_patch_staircase.cpp
#   g++ -O3 -march=native -fopenmp -std=c++17 -o singer_proj_cphf      programs/singer_proj_cphf.cpp
# Arguments of cyclic_paws_staircase / fuse_patch_staircase:
#   aff|proj t q d B n t1_sec min_k_save max_ext max_patch_miss max_N_save threads out_dir seed [fuse_v]
# Arguments of singer_proj_cphf:
#   t q d B n t1_sec min_k_save threads out_dir seed
# Every run writes CA files named t<t>_k<k>_v<q>__N<N>_<tag>.txt into out_dir.
# The original runs used 16 threads (wave 1c, 3) and $THREADS (default 12) threads (wave 4) on a 16-vCPU machine;
# the result depends on the thread count and on timing (see HOW.md), so programs/records/ holds what they found.
O=${1:-out}; TH=${THREADS:-12}; mkdir -p "$O"

# wave 1c
./singer_proj_cphf 4 9 41 3 4 15 88 16 "$O" 122                                   # CA(26241;4,91,9)

# wave 3
./cyclic_paws_staircase aff  4 4 7  8  5 25 57 14 40 1515  16 "$O" 102            # CA(1337;4,57,4), CA(1355;4,58,4)
./cyclic_paws_staircase proj 4 4 17 5  6 25 71 15 40 1767  16 "$O" 106            # CA(1531;4,85,4)
./cyclic_paws_staircase aff  4 5 31 1  3 10 33 14 25 2484  16 "$O" 201            # CA(2265;4,33,5)
./cyclic_paws_staircase proj 4 5 13 4  4 30 46 22 30 3104  16 "$O" 202            # CA(2497;4,52,5), CA(2821;4,53,5), CA(2848;4,54,5)
./cyclic_paws_staircase proj 4 5 13 6  5 30 77 20 30 3724  16 "$O" 205            # CA(3121;4,78,5), CA(3365;4,79,5), CA(3380;4,80,5)
./cyclic_paws_staircase aff  4 7 19 4  4 25 76 18 25 11975 16 "$O" 302            # CA(11095;4,78,7)

# wave 4 (the first lines of wave 4 ran cyclic_paws_staircase, the later ones fuse_patch_staircase;
# fuse_v is not given, so fuse_patch_staircase does not fuse and differs only in its patcher:
# 12 restarts run in parallel instead of 6 in sequence)
./cyclic_paws_staircase proj 4 4 17 5 6 15 85 26 240 1785 $TH "$O" 1103            # CA(1593;4,86,4)
./cyclic_paws_staircase aff  4 5 31 1 3 5  33 14 150 2484 $TH "$O" 1201            # CA(2322;4,34,5)
./fuse_patch_staircase  aff  4 5 31 4 6 20 125 32 160 4344 $TH "$O" 1207           # CA(3925;4,125,5) ... CA(4071;4,135,5) (10 arrays)
./fuse_patch_staircase  aff  5 4 5  6 5 30 29 26 140 6138 $TH "$O" 2103            # CA(5386;5,30,4)
./fuse_patch_staircase  proj 5 4 11 4 6 35 39 26 140 7156 $TH "$O" 2104            # CA(6930;5,47,4)
./fuse_patch_staircase  proj 5 5 11 2 3 30 20 12 100 12484 $TH "$O" 2201           # CA(11046;5,20,5)
./fuse_patch_staircase  proj 5 5 11 4 5 40 40 18 140 18724 $TH "$O" 2203           # CA(16804;5,40,5)
./fuse_patch_staircase  aff  5 7 5  5 3 30 25 14 80  67206 $TH "$O" 2302           # CA(50407;5,25,7), CA(61564;5,26,7)
./fuse_patch_staircase  aff  6 4 11 2 5 30 22 12 80  24555 $TH "$O" 3201           # CA(23085;6,25,4), CA(23900;6,26,4)
./fuse_patch_staircase  proj 6 4 13 2 5 30 22 12 80  24555 $TH "$O" 3202           # CA(22283;6,24,4)
./fuse_patch_staircase  aff  6 5 11 2 4 35 22 10 60  74984 $TH "$O" 3303           # CA(62485;6,22,5)
./fuse_patch_staircase  aff  4 11 7 4 2 25 27 14 80  43790 $TH "$O" 1601           # CA(29271;4,28,11)
./fuse_patch_staircase  proj 4 13 17 2 2 30 30 14 80 83472 $TH "$O" 1604           # CA(81958;4,35,13)
./fuse_patch_staircase  aff  4 16 7 5 2 30 35 10 60  169054 $TH "$O" 1606          # CA(131056;4,35,16)
