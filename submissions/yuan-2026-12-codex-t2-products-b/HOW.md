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
  CA_121_2_12_11.txt: Christopher Smolen
  table/constructions/smolen-2026-11-t2-gaps-pca/CA_181_2_18_11.txt: Christopher Smolen (the all-zero row and the cyclic shifts of a cover starter of Meagher and Stevens 2005); a construction file of the table (also submissions/smolen-2026-11-t2-gaps-pca/CA_181_2_18_11.txt), not a table row
  CA_231_2_143_11.txt: Christopher Smolen
  CA_242_2_145_11.txt: Oleksii Kukuiev
  CA_246_2_146_11.txt: Oleksii Kukuiev
  CA_342_2_1711_11.txt.gz: Oleksii Kukuiev
  CA_343_2_1712_11.txt.gz: Oleksii Kukuiev
  CA_346_2_1713_11.txt.gz: Oleksii Kukuiev
  CA_348_2_1714_11.txt.gz: Oleksii Kukuiev
  CA_144_2_7_12.txt: Brendan McKay (the squares, as stored in SageMath)
  CA_164_2_13_12.txt: Oleksii Kukuiev
  CA_165_2_14_12.txt: Christopher Smolen
  CA_168_2_15_12.txt: Christopher Smolen
  CA_185_2_16_12.txt: Li Haoqian
  CA_199_2_18_12.txt: Christopher Smolen
  CA_210_2_19_12.txt: Christopher Smolen
  CA_221_2_20_12.txt: Christopher Smolen
  CA_276_2_57_12.txt: Oleksii Kukuiev (the starting array CA(277; 2, 57, 12)), Bai XunDi (the post-optimisation)
  CA_312_2_226_12.txt: Alexander LaVerdi and Christopher Smolen (the starting array CA(319; 2, 226, 12)), Bai XunDi (the post-optimisation)
  CA_169_2_14_13.txt: Christopher Smolen
  CA_301_2_32_13.txt: Lobb, Colbourn, Danziger, Stevens and Torres-Jimenez 2012
  CA_309_2_33_13.txt: Lobb, Colbourn, Danziger, Stevens and Torres-Jimenez 2012
  CA_340_2_197_13.txt: Oleksii Kukuiev
  CA_377_2_252_13.txt: Oleksii Kukuiev
  CA_423_2_326_13.txt: Oleksii Kukuiev

Program: the arrays were found on 2026-12-12 by AI agents (Codex (OpenAI)), which wrote and ran these programs.
programs/build.py (Python 3, standard library only) is the construction code of the runs in one file:
`python3 programs/build.py pca V A ROWS_A B ROWS_B K -o FILE` writes the partitioned product of the table files A and B
with the rows ROWS_A of A and ROWS_B of B (0-based, in this order; a-b is a range) and its first K columns (K is always
the full width here); `python3 programs/build.py disjoint V A ROWS_A COLS_A B ROWS_B COLS_B -o FILE` the product (2);
`python3 programs/build.py generalized V A B -o FILE` the product (2) with s = r = 1 and first rows. Ingredients are read
from ../../table/arrays/ (run it from this folder; --table DIR changes that); a name ending in .txt is also read as
.txt.gz, and a path such as table/constructions/... is read from the repository root.
`python3 programs/build.py all programs/recipes.tsv OUTDIR yuan-2026-12-codex-t2-products-b` rebuilds every array of this folder.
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
17 arrays below are exact on rerun: every choice was made by pca_scan.cpp, blocks.py or no choice at all, and rerunning
those programs on the table files today gave the same rows, so the command rebuilds the array exactly (checked: same
canonical sha256). For the other 6 the rows came from time-limited or randomized searches (pca_blocks_bound and the
others); the rows are their recorded output (programs/search/rows.tsv, the record), and the command rebuilds the array
exactly from it. Rerunning those searches today on the run's recorded inputs gave the same rows, but a fresh run of
pca_blocks_bound from one file can return other rows with the same number of good columns (its generator is shared
across the whole input), and some searches hit their time limit, so on another machine they may give other rows
(a valid array of the same size, by the construction, when the number of good columns is the same).
Every array of this folder was rebuilt with the command below from table/arrays at main 81ed105 and checked with
ca_verify (all column pairs covered); the canonical sha256 matched the submitted file for all 23.

    CA(452; 2, 20405, 11)  CA_452_2_20405_11.txt  `python3 programs/build.py pca 11 CA_342_2_1711_11.txt.gz 0-10 CA_121_2_12_11.txt 0-10 20405 -o CA_452_2_20405_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(453; 2, 20416, 11)  CA_453_2_20416_11.txt  `python3 programs/build.py pca 11 CA_343_2_1712_11.txt.gz 0-10 CA_121_2_12_11.txt 0-10 20416 -o CA_453_2_20416_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(456; 2, 20427, 11)  CA_456_2_20427_11.txt  `python3 programs/build.py pca 11 CA_346_2_1713_11.txt.gz 0-10 CA_121_2_12_11.txt 0-10 20427 -o CA_456_2_20427_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(458; 2, 20438, 11)  CA_458_2_20438_11.txt  `python3 programs/build.py pca 11 CA_121_2_12_11.txt 0-10 CA_348_2_1714_11.txt.gz 44-54 20438 -o CA_458_2_20438_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(462; 2, 20592, 11)  CA_462_2_20592_11.txt  `python3 programs/build.py pca 11 CA_242_2_145_11.txt 10-20 CA_231_2_143_11.txt 0-10 20592 -o CA_462_2_20592_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(486; 2, 21170, 11)  CA_486_2_21170_11.txt  `python3 programs/build.py generalized 11 CA_242_2_145_11.txt CA_246_2_146_11.txt -o CA_486_2_21170_11.txt`  [no choices]
    CA(521; 2, 30798, 11)  CA_521_2_30798_11.txt  `python3 programs/build.py generalized 11 CA_342_2_1711_11.txt.gz table/constructions/smolen-2026-11-t2-gaps-pca/CA_181_2_18_11.txt -o CA_521_2_30798_11.txt`  [no choices]
    CA(341; 2, 240, 12)  CA_341_2_240_12.txt  `python3 programs/build.py disjoint 12 CA_168_2_15_12.txt 0-8 0-14 CA_185_2_16_12.txt 50,80,130 0-15 -o CA_341_2_240_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(428; 2, 741, 12)  CA_428_2_741_12.txt  `python3 programs/build.py disjoint 12 CA_164_2_13_12.txt 12,15-17,19-21 0-12 CA_276_2_57_12.txt 12,32,63,78,121 0-56 -o CA_428_2_741_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(431; 2, 798, 12)  CA_431_2_798_12.txt  `python3 programs/build.py disjoint 12 CA_165_2_14_12.txt 4,27,45,68,132 0-13 CA_276_2_57_12.txt 12,32,63,78,121 0-56 -o CA_431_2_798_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(444; 2, 1582, 12)  CA_444_2_1582_12.txt  `python3 programs/build.py disjoint 12 CA_144_2_7_12.txt 0,14,44,59,82,102,112,123,141 0-6 CA_312_2_226_12.txt 151,156,162 0-225 -o CA_444_2_1582_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(465; 2, 3150, 12)  CA_465_2_3150_12.txt  `python3 programs/build.py pca 12 CA_312_2_226_12.txt 178,220,192,206,276,234,96,290,248,262,164,304 CA_165_2_14_12.txt 117,79,41,3,134,96,58,20,151,113,75,37 3150 -o CA_465_2_3150_12.txt`  [rows: pca_blocks_bound_long, pca_cols_short; record]
    CA(468; 2, 3390, 12)  CA_468_2_3390_12.txt  `python3 programs/build.py disjoint 12 CA_168_2_15_12.txt 0-8 0-14 CA_312_2_226_12.txt 151,156,162 0-225 -o CA_468_2_3390_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(485; 2, 3609, 12)  CA_485_2_3609_12.txt  `python3 programs/build.py pca 12 CA_312_2_226_12.txt 178,220,192,206,276,234,96,290,248,262,164,304 CA_185_2_16_12.txt 143,157,2,16,30,44,58,72,86,0,114,129 3609 -o CA_485_2_3609_12.txt`  [rows: pca_blocks_bound_long, pca_cols_search; record]
    CA(491; 2, 3616, 12)  CA_491_2_3616_12.txt  `python3 programs/build.py disjoint 12 CA_185_2_16_12.txt 50,80,130 0-15 CA_312_2_226_12.txt 151,156,162 0-225 -o CA_491_2_3616_12.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(499; 2, 4061, 12)  CA_499_2_4061_12.txt  `python3 programs/build.py pca 12 CA_312_2_226_12.txt 178,220,192,206,276,234,96,290,248,262,164,304 CA_199_2_18_12.txt 0,12,30,48,66,84,102,120,138,156,174,192 4061 -o CA_499_2_4061_12.txt`  [rows: pca_blocks_bound_long, pca_cols_short; record]
    CA(510; 2, 4287, 12)  CA_510_2_4287_12.txt  `python3 programs/build.py pca 12 CA_312_2_226_12.txt 178,220,192,206,276,234,96,290,248,262,164,304 CA_210_2_19_12.txt 0,95,114,133,152,171,190,209,19,38,57,76 4287 -o CA_510_2_4287_12.txt`  [rows: pca_blocks_bound_long, pca_cols_64; record]
    CA(521; 2, 4513, 12)  CA_521_2_4513_12.txt  `python3 programs/build.py pca 12 CA_312_2_226_12.txt 178,220,192,206,276,234,96,290,248,262,164,304 CA_221_2_20_12.txt 0-11 4513 -o CA_521_2_4513_12.txt`  [rows: pca_blocks_bound_long, pca_scan; record]
    CA(457; 2, 437, 13)  CA_457_2_437_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_301_2_32_13.txt 31,63,95,127,159,191,223,255-260 437 -o CA_457_2_437_13.txt`  [rows: pca_scan, blocks lcdst; exact on rerun]
    CA(465; 2, 450, 13)  CA_465_2_450_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_309_2_33_13.txt 0,33,66,99,132,165,198,231,264-268 450 -o CA_465_2_450_13.txt`  [rows: pca_scan, blocks lcdst; exact on rerun]
    CA(496; 2, 2743, 13)  CA_496_2_2743_13.txt  `python3 programs/build.py pca 13 CA_340_2_197_13.txt 90-102 CA_169_2_14_13.txt 0-12 2743 -o CA_496_2_2743_13.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(533; 2, 3510, 13)  CA_533_2_3510_13.txt  `python3 programs/build.py pca 13 CA_377_2_252_13.txt 13-25 CA_169_2_14_13.txt 0-12 3510 -o CA_533_2_3510_13.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(579; 2, 4528, 13)  CA_579_2_4528_13.txt  `python3 programs/build.py pca 13 CA_169_2_14_13.txt 0-12 CA_423_2_326_13.txt 12,29,46,63,80,97,114,131,148,165,182,199,216 4528 -o CA_579_2_4528_13.txt`  [rows: pca_scan, pca_ap_scan; record]

AI tools used: yes
