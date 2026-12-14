# How these arrays were built

Construction: products of two arrays of the table, of two kinds.
(1) Partitioned covering-array product (C. J. Colbourn, S. S. Martirosyan, G. L. Mullen, D. Shasha, G. B. Sherwood
and J. L. Yucas, Products of mixed covering arrays of strength two, J. Combin. Des. 14 (2006) 124-138; C. J. Colbourn
and J. Torres-Jimenez, Profiles of covering arrays of strength two, J. Algorithms Comput. 44 (2013) 31-59). From A =
CA(N_A; 2, k_A, v) choose v rows R_A; the good columns of A are those where the rows R_A carry v different symbols
(g_A of them). In every column rename the symbols so that row R_A[i] gets symbol i in the good columns (first
appearance order, the other symbols following in increasing order); likewise for B with rows R_B. The product has
N = N_A + N_B - v rows and k = g_A g_B + (k_A - g_A) g_B + g_A (k_B - g_B) columns: the pairs (good column of A,
good column of B), then (other column of A, good column of B), then (good column of A, other column of B). Row i < v is
i on the first kind of column, row R_A[i] of A on the second and row R_B[i] of B on the third; the other rows of A follow
(each A column copied to its pairs), then the other rows of B (each B column copied). programs/build.py fixes the order. Every array here uses all k columns (none is a column prefix of a wider product).
(2) Generalized direct product with disjoint constant rows (Colbourn and Torres-Jimenez 2013, Corollary 4.3): s rows of
A that differ pairwise in each of the chosen columns C_A are renamed to the constants 0..s-1, r such rows of B (columns
C_B) to s..s+r-1 (s + r <= v); those rows are deleted and the remaining rows of A and B are combined as in the direct
product: N = N_A + N_B - s - r, k = |C_A| |C_B|. The arrays named "generalized" use s = r = 1 and the first row of
each ingredient (all columns).
The rows (and, for (2), the columns) are the only choices; they were chosen by the search programs listed below.

Built from: these table files (read from table/arrays/ unless a path is given; all ca-tools, CC BY 4.0), with the credit given in the table:
  CA_169_2_14_13.txt: Christopher Smolen
  CA_426_2_327_13.txt: Oleksii Kukuiev
  CA_434_2_344_13.txt: Oleksii Kukuiev
  CA_435_2_345_13.txt: Oleksii Kukuiev
  CA_256_2_17_16.txt: Christopher Smolen
  CA_285_2_18_16.txt: Bai XunDi
  CA_496_2_288_16.txt: Christopher Smolen
  CA_550_2_362_16.txt: Oleksii Kukuiev
  CA_289_2_18_17.txt: Christopher Smolen
  CA_353_2_21_17.txt: Oleksii Kukuiev
  CA_589_2_325_17.txt: Oleksii Kukuiev
  CA_357_2_20_18.txt: Oleksii Kukuiev
  CA_630_2_57_18.txt: Oleksii Kukuiev
  CA_525_2_24_22.txt: Oleksii Kukuiev
  CA_946_2_57_22.txt: Lobb, Colbourn, Danziger, Stevens and Torres-Jimenez 2012
  CA_529_2_24_23.txt: Christopher Smolen
  CA_996_2_49_23.txt: Li Haoqian
  CA_1000_2_50_23.txt: Li Haoqian
  CA_1007_2_51_23.txt: Li Haoqian
  CA_1019_2_58_23.txt: Lobb, Colbourn, Danziger, Stevens and Torres-Jimenez 2012

Program: the arrays were found on 2026-12-12 by AI agents (Codex (OpenAI)), which wrote and ran these programs.
programs/build.py (Python 3, standard library only) is the construction code of the runs in one file:
`python3 programs/build.py pca V A ROWS_A B ROWS_B K -o FILE` writes the partitioned product of the table files A and B
with the rows ROWS_A of A and ROWS_B of B (0-based, in this order; a-b is a range) and its first K columns (K is always
the full width here); `python3 programs/build.py disjoint V A ROWS_A COLS_A B ROWS_B COLS_B -o FILE` the product (2);
`python3 programs/build.py generalized V A B -o FILE` the product (2) with s = r = 1 and first rows. Ingredients are read
from ../../table/arrays/ (run it from this folder; --table DIR changes that); a name ending in .txt is also read as
.txt.gz, and a path such as table/constructions/... is read from the repository root.
`python3 programs/build.py all programs/recipes.tsv OUTDIR yuan-2026-12-codex-t2-products-c` rebuilds every array of this folder.
The rows were chosen by programs/search/ (C++11, `c++ -O3 -std=c++11 -o pca_scan programs/search/pca_scan.cpp`, likewise
for the others; each reads lines "v file [start rows]" from the file named by its argument and prints v, N, k, the
number of good columns, the file, the rows chosen and some counters):
  pca_scan.cpp: the first block of v consecutive rows with the most good columns (deterministic);
  pca_blocks_bound.cpp: branch and bound over v-row sets, rows in a shuffled order (mt19937 seed 32761212, one generator
  for the whole input), 0.10 s per file; pca_blocks_bound_long.cpp the same with 1.0 s;
  pca_cols_search.cpp, pca_cols_short.cpp, pca_cols_desc.cpp, pca_cols_64.cpp: for k <= 25 (63), tries column sets of
  growing (pca_cols_desc, pca_cols_64: falling) size and looks for v rows that differ on all of them, 3.0 s, 0.25 s,
  3.0 s and 0.5 s per file; pca_ap_scan.cpp: rows in arithmetic progressions modulo N, 0.05 s per file;
  blocks.py (Python): `python3 programs/search/blocks.py clique|drop|lcdst FILE V` for the disjoint row blocks (largest set
  of rows differing in every column; greedy blocks on fewer columns) and for the rows of the LCDST arrays (a regular
  block of the developed starter plus consecutive rows of its fixed-symbol tail), all deterministic;
  focused_blocks.py: the run's randomized greedy block finder (seeded), shipped for reference.
programs/search/rows.tsv records, for every ingredient used, the rows (and, for the disjoint products, the columns
kept), the number of good (kept) columns, the program that chose them, the start rows it was given and whether a rerun today gave the same rows.
8 arrays below are exact on rerun: every choice was made by pca_scan.cpp, blocks.py or no choice at all, and rerunning
those programs on the table files today gave the same rows, so the command rebuilds the array exactly (checked: same
canonical sha256). For the other 6 the rows came from time-limited or randomized searches (pca_blocks_bound and the
others); the rows are their recorded output (programs/search/rows.tsv, the record), and the command rebuilds the array
exactly from it. Rerunning those searches today on the run's recorded inputs gave the same rows, but a fresh run of
pca_blocks_bound from one file can return other rows with the same number of good columns (its generator is shared
across the whole input), and some searches hit their time limit, so on another machine they may give other rows
(a valid array of the same size, by the construction, when the number of good columns is the same).
Every array of this folder was rebuilt with the command below from table/arrays at main 81ed105 and checked with
ca_verify (all column pairs covered); the canonical sha256 matched the submitted file for all 14.

    CA(582; 2, 4541, 13)  CA_582_2_4541_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_426_2_327_13.txt 12,172,104,121,53,19,155,70,206,87,36,138,189 4541 -o CA_582_2_4541_13.txt`  [rows: pca_scan, pca_blocks_bound_long; record]
    CA(590; 2, 4779, 13)  CA_590_2_4779_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_434_2_344_13.txt 12,336,9,5,11,1,4,6,10,2,7,8,3 4779 -o CA_590_2_4779_13.txt`  [rows: pca_scan, pca_blocks_bound_long; record]
    CA(591; 2, 4791, 13)  CA_591_2_4791_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_435_2_345_13.txt 0-12 4791 -o CA_591_2_4791_13.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(525; 2, 304, 16)  CA_525_2_304_16.txt  `python3 programs/build.py pca 16 CA_256_2_17_16.txt 0-15 CA_285_2_18_16.txt 48,252,220,187,155,122,89,56,23,277,245,212,180,147,114,81 304 -o CA_525_2_304_16.txt`  [rows: pca_scan, pca_cols_search; record]
    CA(765; 2, 5072, 16)  CA_765_2_5072_16.txt  `python3 programs/build.py pca 16 CA_285_2_18_16.txt 185-200 CA_496_2_288_16.txt 0-15 5072 -o CA_765_2_5072_16.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(790; 2, 6081, 16)  CA_790_2_6081_16.txt  `python3 programs/build.py pca 16 CA_256_2_17_16.txt 0-15 CA_550_2_362_16.txt 272-287 6081 -o CA_790_2_6081_16.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(625; 2, 361, 17)  CA_625_2_361_17.txt  `python3 programs/build.py pca 17 CA_353_2_21_17.txt 266,20,301,41,23,176,291,273,312,328,282,277,12-14,3,17 CA_289_2_18_17.txt 0-16 361 -o CA_625_2_361_17.txt`  [rows: pca_cols_short, pca_scan; record]
    CA(861; 2, 5831, 17)  CA_861_2_5831_17.txt  `python3 programs/build.py pca 17 CA_289_2_18_17.txt 0-16 CA_589_2_325_17.txt 321-337 5831 -o CA_861_2_5831_17.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(969; 2, 1096, 18)  CA_969_2_1096_18.txt  `python3 programs/build.py pca 18 CA_357_2_20_18.txt 323,286,249,212,175,138,101,64,27,351,314,277,240,203,166,129,92,55 CA_630_2_57_18.txt 95-112 1096 -o CA_969_2_1096_18.txt`  [rows: pca_cols_short, pca_scan; record]
    CA(1449; 2, 1354, 22)  CA_1449_2_1354_22.txt  `python3 programs/build.py pca 22 CA_525_2_24_22.txt 229,300,71,371,142,442,213,513,284,55,355,126,426,197,497,268,39,339,110,410,181,481 CA_946_2_57_22.txt 0,57,114,171,228,285,342,399,456,513,570,627,684,741,798,855-861 1354 -o CA_1449_2_1354_22.txt`  [rows: pca_cols_desc, blocks lcdst; record]
    CA(1502; 2, 1157, 23)  CA_1502_2_1157_23.txt  `python3 programs/build.py pca 23 CA_529_2_24_23.txt 0-22 CA_996_2_49_23.txt 728-750 1157 -o CA_1502_2_1157_23.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(1506; 2, 1177, 23)  CA_1506_2_1177_23.txt  `python3 programs/build.py pca 23 CA_529_2_24_23.txt 0-22 CA_1000_2_50_23.txt 843-865 1177 -o CA_1506_2_1177_23.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(1513; 2, 1201, 23)  CA_1513_2_1201_23.txt  `python3 programs/build.py pca 23 CA_529_2_24_23.txt 0-22 CA_1007_2_51_23.txt 776-798 1201 -o CA_1513_2_1201_23.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(1525; 2, 1378, 23)  CA_1525_2_1378_23.txt  `python3 programs/build.py pca 23 CA_529_2_24_23.txt 0-22 CA_1019_2_58_23.txt 57,115,173,231,289,347,405,463,521,579,637,695,753,811,869,927-934 1378 -o CA_1525_2_1378_23.txt`  [rows: pca_scan, blocks lcdst; exact on rerun]

AI tools used: yes
