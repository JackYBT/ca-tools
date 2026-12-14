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
  CA_18_2_52_3.txt: Christopher Smolen
  CA_21_2_96_3.txt: Christopher Smolen
  CA_23_2_138_3.txt: Christopher Smolen
  CA_25_2_6_5.txt: orthogonal array of Bose 1938 (the construction)
  CA_45_2_35_5.txt: Christopher Smolen
  CA_46_2_36_5.txt: Christopher Smolen
  CA_47_2_39_5.txt: O. Uğur
  CA_48_2_40_5.txt: Oleksii Kukuiev
  CA_53_2_54_5.txt: Christopher Smolen (the starting array CA(54; 2, 54, 5)), Bai XunDi (the post-optimisation)
  CA_54_2_55_5.txt: Christopher Smolen (the starting array CA(55; 2, 55, 5)), Bai XunDi (the post-optimisation)
  CA_49_2_8_7.txt: orthogonal array of Bose 1938 (the construction)
  CA_91_2_63_7.txt: Christopher Smolen
  CA_93_2_64_7.txt: Oleksii Kukuiev
  CA_94_2_65_7.txt: Oleksii Kukuiev
  CA_95_2_66_7.txt: Oleksii Kukuiev
  CA_99_2_70_7.txt: Oleksii Kukuiev
  CA_100_2_71_7.txt: Oleksii Kukuiev
  CA_103_2_82_7.txt: Oleksii Kukuiev
  CA_104_2_84_7.txt: Oleksii Kukuiev
  CA_105_2_86_7.txt: Oleksii Kukuiev
  CA_106_2_87_7.txt: Oleksii Kukuiev
  CA_108_2_89_7.txt: Oleksii Kukuiev
  CA_109_2_91_7.txt: M. Drake Stapleton
  CA_110_2_96_7.txt: Oleksii Kukuiev
  CA_111_2_97_7.txt: Oleksii Kukuiev
  CA_112_2_100_7.txt: Oleksii Kukuiev
  CA_114_2_105_7.txt: Oleksii Kukuiev
  CA_115_2_109_7.txt: Christopher Smolen (the starting array CA(115; 2, 101, 7)), Bai XunDi (the post-optimisation)
  CA_117_2_111_7.txt: Christopher Smolen (the starting array CA(120; 2, 111, 7)), Bai XunDi (the post-optimisation)
  CA_121_2_128_7.txt: Christopher Smolen (the starting array CA(124; 2, 128, 7)), Bai XunDi (the post-optimisation)
  CA_133_2_502_7.txt: Christopher Smolen (the starting array CA(133; 2, 497, 7)), Bai XunDi (the post-optimisation)
  CA_134_2_504_7.txt: Oleksii Kukuiev (the starting array CA(136; 2, 504, 7)), Bai XunDi (the post-optimisation)
  CA_136_2_524_7.txt: Christopher Smolen (the starting array CA(133; 2, 497, 7)), Bai XunDi (the post-optimisation)
  CA_139_2_535_7.txt: Christopher Smolen (the starting array CA(133; 2, 497, 7)), Bai XunDi (the post-optimisation)
  CA_143_2_568_7.txt: Christopher Smolen (the starting array CA(143; 2, 560, 7)), Bai XunDi (the post-optimisation)
  CA_64_2_9_8.txt: orthogonal array of Bose 1938 (the construction)
  CA_120_2_80_8.txt: Christopher Smolen
  CA_121_2_81_8.txt: Oleksii Kukuiev
  CA_127_2_83_8.txt: Oleksii Kukuiev
  CA_129_2_84_8.txt: Oleksii Kukuiev
  CA_131_2_85_8.txt: Oleksii Kukuiev
  CA_134_2_98_8.txt: Christopher Smolen
  CA_137_2_102_8.txt: Oleksii Kukuiev
  CA_139_2_103_8.txt: Oleksii Kukuiev
  CA_148_2_128_8.txt: Oleksii Kukuiev
  CA_151_2_130_8.txt: Oleksii Kukuiev
  CA_176_2_727_8.txt: Oleksii Kukuiev
  CA_177_2_729_8.txt: Oleksii Kukuiev
  CA_178_2_732_8.txt: Oleksii Kukuiev
  CA_179_2_733_8.txt: Oleksii Kukuiev
  CA_180_2_734_8.txt: Oleksii Kukuiev (the starting array CA(181; 2, 734, 8)), Bai XunDi (the post-optimisation)
  CA_182_2_738_8.txt: Oleksii Kukuiev
  CA_183_2_740_8.txt: Oleksii Kukuiev
  CA_81_2_10_9.txt: orthogonal array of Bose 1938 (the construction)
  CA_98_2_11_9.txt: Matt Van Horn
  CA_153_2_99_9.txt: Christopher Smolen
  CA_169_2_104_9.txt: Oleksii Kukuiev
  CA_178_2_132_9.txt: Oleksii Kukuiev
  CA_179_2_133_9.txt: Oleksii Kukuiev
  CA_181_2_135_9.txt: Oleksii Kukuiev
  CA_182_2_136_9.txt: Oleksii Kukuiev
  CA_225_2_988_9.txt: Oleksii Kukuiev
  CA_226_2_994_9.txt: Oleksii Kukuiev
  CA_227_2_995_9.txt: Oleksii Kukuiev
  CA_229_2_1004_9.txt: Oleksii Kukuiev (the starting array CA(229; 2, 997, 9)), Bai XunDi (the post-optimisation)
  CA_233_2_1011_9.txt: Oleksii Kukuiev
  CA_116_2_12_10.txt: Oleksii Kukuiev
  CA_120_2_13_10.txt: Christopher Smolen
  CA_136_2_15_10.txt: Meagher and Stevens 2005
  CA_145_2_16_10.txt: Colbourn, Martirosyan, Mullen, Shasha, Sherwood and Yucas 2006
  CA_220_2_170_10.txt: Alexander LaVerdi and Christopher Smolen (the starting array CA(225; 2, 170, 10)), Bai XunDi (the post-optimisation)
  CA_225_2_172_10.txt: M. Drake Stapleton
  CA_228_2_174_10.txt: Matt Van Horn (the starting array CA(234; 2, 172, 10)), Bai XunDi (the post-optimisation)
  CA_121_2_12_11.txt: Christopher Smolen
  CA_242_2_145_11.txt: Oleksii Kukuiev
  CA_246_2_146_11.txt: Oleksii Kukuiev

Program: the arrays were found on 2026-12-12 by AI agents (Codex (OpenAI)), which wrote and ran these programs.
programs/build.py (Python 3, standard library only) is the construction code of the runs in one file:
`python3 programs/build.py pca V A ROWS_A B ROWS_B K -o FILE` writes the partitioned product of the table files A and B
with the rows ROWS_A of A and ROWS_B of B (0-based, in this order; a-b is a range) and its first K columns (K is always
the full width here); `python3 programs/build.py disjoint V A ROWS_A COLS_A B ROWS_B COLS_B -o FILE` the product (2);
`python3 programs/build.py generalized V A B -o FILE` the product (2) with s = r = 1 and first rows. Ingredients are read
from ../../table/arrays/ (run it from this folder; --table DIR changes that); a name ending in .txt is also read as
.txt.gz, and a path such as table/constructions/... is read from the repository root.
`python3 programs/build.py all programs/recipes.tsv OUTDIR yuan-2026-12-codex-t2-products-a` rebuilds every array of this folder.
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
76 arrays below are exact on rerun: every choice was made by pca_scan.cpp, blocks.py or no choice at all, and rerunning
those programs on the table files today gave the same rows, so the command rebuilds the array exactly (checked: same
canonical sha256). For the other 18 the rows came from time-limited or randomized searches (pca_blocks_bound and the
others); the rows are their recorded output (programs/search/rows.tsv, the record), and the command rebuilds the array
exactly from it. Rerunning those searches today on the run's recorded inputs gave the same rows (except the rows of CA_136_2_15_10.txt, chosen by focused_blocks.py, which was not rerun), but a fresh run of
pca_blocks_bound from one file can return other rows with the same number of good columns (its generator is shared
across the whole input), and some searches hit their time limit, so on another machine they may give other rows
(a valid array of the same size, by the construction, when the number of good columns is the same).
Every array of this folder was rebuilt with the command below from table/arrays at main 81ed105 and checked with
ca_verify (all column pairs covered); the canonical sha256 matched the submitted file for all 94.

    CA(38; 2, 6084, 3)  CA_38_2_6084_3.txt  `python3 programs/build.py pca 3 CA_18_2_52_3.txt 8-10 CA_23_2_138_3.txt 19-21 6084 -o CA_38_2_6084_3.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(41; 2, 12897, 3)  CA_41_2_12897_3.txt  `python3 programs/build.py pca 3 CA_23_2_138_3.txt 19-21 CA_21_2_96_3.txt 18-20 12897 -o CA_41_2_12897_3.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(67; 2, 225, 5)  CA_67_2_225_5.txt  `python3 programs/build.py pca 5 CA_25_2_6_5.txt 0-4 CA_47_2_39_5.txt 10-14 225 -o CA_67_2_225_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(68; 2, 230, 5)  CA_68_2_230_5.txt  `python3 programs/build.py pca 5 CA_25_2_6_5.txt 0-4 CA_48_2_40_5.txt 10-14 230 -o CA_68_2_230_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(73; 2, 313, 5)  CA_73_2_313_5.txt  `python3 programs/build.py pca 5 CA_25_2_6_5.txt 0-4 CA_53_2_54_5.txt 0-4 313 -o CA_73_2_313_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(74; 2, 320, 5)  CA_74_2_320_5.txt  `python3 programs/build.py pca 5 CA_25_2_6_5.txt 0-4 CA_54_2_55_5.txt 10-14 320 -o CA_74_2_320_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(87; 2, 1320, 5)  CA_87_2_1320_5.txt  `python3 programs/build.py pca 5 CA_45_2_35_5.txt 0-4 CA_47_2_39_5.txt 10-14 1320 -o CA_87_2_1320_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(88; 2, 1350, 5)  CA_88_2_1350_5.txt  `python3 programs/build.py pca 5 CA_46_2_36_5.txt 0-4 CA_47_2_39_5.txt 10-14 1350 -o CA_88_2_1350_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(93; 2, 1835, 5)  CA_93_2_1835_5.txt  `python3 programs/build.py pca 5 CA_53_2_54_5.txt 0-4 CA_45_2_35_5.txt 0-4 1835 -o CA_93_2_1835_5.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(141; 2, 546, 7)  CA_141_2_546_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_99_2_70_7.txt 6-12 546 -o CA_141_2_546_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(142; 2, 554, 7)  CA_142_2_554_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_100_2_71_7.txt 8,2,39,14,20,33,45 554 -o CA_142_2_554_7.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(145; 2, 640, 7)  CA_145_2_640_7.txt  `python3 programs/build.py pca 7 CA_103_2_82_7.txt 0-6 CA_49_2_8_7.txt 0-6 640 -o CA_145_2_640_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(146; 2, 658, 7)  CA_146_2_658_7.txt  `python3 programs/build.py pca 7 CA_104_2_84_7.txt 7-13 CA_49_2_8_7.txt 0-6 658 -o CA_146_2_658_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(147; 2, 672, 7)  CA_147_2_672_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_105_2_86_7.txt 7-13 672 -o CA_147_2_672_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(148; 2, 679, 7)  CA_148_2_679_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_106_2_87_7.txt 7-13 679 -o CA_148_2_679_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(150; 2, 693, 7)  CA_150_2_693_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_108_2_89_7.txt 14-20 693 -o CA_150_2_693_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(151; 2, 711, 7)  CA_151_2_711_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_109_2_91_7.txt 0-6 711 -o CA_151_2_711_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(152; 2, 750, 7)  CA_152_2_750_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_110_2_96_7.txt 0-6 750 -o CA_152_2_750_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(153; 2, 756, 7)  CA_153_2_756_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_111_2_97_7.txt 7-13 756 -o CA_153_2_756_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(154; 2, 777, 7)  CA_154_2_777_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_112_2_100_7.txt 7-13 777 -o CA_154_2_777_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(156; 2, 816, 7)  CA_156_2_816_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_114_2_105_7.txt 0,71,111,95,103,87,79 816 -o CA_156_2_816_7.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(157; 2, 845, 7)  CA_157_2_845_7.txt  `python3 programs/build.py pca 7 CA_115_2_109_7.txt 6,32,23,50,59,41,14 CA_49_2_8_7.txt 0-6 845 -o CA_157_2_845_7.txt`  [rows: pca_blocks_bound, pca_scan; record]
    CA(159; 2, 859, 7)  CA_159_2_859_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_117_2_111_7.txt 6,34,7,16,52,25,43 859 -o CA_159_2_859_7.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(163; 2, 1000, 7)  CA_163_2_1000_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_121_2_128_7.txt 0-6 1000 -o CA_163_2_1000_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(175; 2, 3956, 7)  CA_175_2_3956_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_133_2_502_7.txt 28-34 3956 -o CA_175_2_3956_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(176; 2, 3976, 7)  CA_176_2_3976_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_134_2_504_7.txt 21-27 3976 -o CA_176_2_3976_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(178; 2, 4116, 7)  CA_178_2_4116_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_136_2_524_7.txt 21-27 4116 -o CA_178_2_4116_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(181; 2, 4195, 7)  CA_181_2_4195_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_139_2_535_7.txt 28-34 4195 -o CA_181_2_4195_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(182; 2, 4200, 7)  CA_182_2_4200_7.txt  `python3 programs/build.py pca 7 CA_94_2_65_7.txt 49-55 CA_95_2_66_7.txt 49-55 4200 -o CA_182_2_4200_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(183; 2, 4312, 7)  CA_183_2_4312_7.txt  `python3 programs/build.py pca 7 CA_99_2_70_7.txt 6-12 CA_91_2_63_7.txt 0-6 4312 -o CA_183_2_4312_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(184; 2, 4375, 7)  CA_184_2_4375_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_100_2_71_7.txt 8,2,39,14,20,33,45 4375 -o CA_184_2_4375_7.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(185; 2, 4480, 7)  CA_185_2_4480_7.txt  `python3 programs/build.py pca 7 CA_49_2_8_7.txt 0-6 CA_143_2_568_7.txt 66-72 4480 -o CA_185_2_4480_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(187; 2, 5054, 7)  CA_187_2_5054_7.txt  `python3 programs/build.py pca 7 CA_103_2_82_7.txt 0-6 CA_91_2_63_7.txt 0-6 5054 -o CA_187_2_5054_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(188; 2, 5194, 7)  CA_188_2_5194_7.txt  `python3 programs/build.py pca 7 CA_104_2_84_7.txt 7-13 CA_91_2_63_7.txt 0-6 5194 -o CA_188_2_5194_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(189; 2, 5306, 7)  CA_189_2_5306_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_105_2_86_7.txt 7-13 5306 -o CA_189_2_5306_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(190; 2, 5362, 7)  CA_190_2_5362_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_106_2_87_7.txt 7-13 5362 -o CA_190_2_5362_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(192; 2, 5474, 7)  CA_192_2_5474_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_108_2_89_7.txt 14-20 5474 -o CA_192_2_5474_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(193; 2, 5614, 7)  CA_193_2_5614_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_109_2_91_7.txt 0-6 5614 -o CA_193_2_5614_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(194; 2, 5922, 7)  CA_194_2_5922_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_110_2_96_7.txt 0-6 5922 -o CA_194_2_5922_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(195; 2, 5971, 7)  CA_195_2_5971_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_111_2_97_7.txt 7-13 5971 -o CA_195_2_5971_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(196; 2, 6139, 7)  CA_196_2_6139_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_112_2_100_7.txt 7-13 6139 -o CA_196_2_6139_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(198; 2, 6398, 7)  CA_198_2_6398_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_114_2_105_7.txt 0-6 6398 -o CA_198_2_6398_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(199; 2, 6671, 7)  CA_199_2_6671_7.txt  `python3 programs/build.py pca 7 CA_115_2_109_7.txt 0-6 CA_91_2_63_7.txt 0-6 6671 -o CA_199_2_6671_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(201; 2, 6860, 7)  CA_201_2_6860_7.txt  `python3 programs/build.py pca 7 CA_104_2_84_7.txt 7-13 CA_104_2_84_7.txt 7-13 6860 -o CA_201_2_6860_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(202; 2, 7000, 7)  CA_202_2_7000_7.txt  `python3 programs/build.py pca 7 CA_104_2_84_7.txt 7-13 CA_105_2_86_7.txt 7-13 7000 -o CA_202_2_7000_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(203; 2, 7140, 7)  CA_203_2_7140_7.txt  `python3 programs/build.py pca 7 CA_105_2_86_7.txt 7-13 CA_105_2_86_7.txt 7-13 7140 -o CA_203_2_7140_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(204; 2, 7210, 7)  CA_204_2_7210_7.txt  `python3 programs/build.py pca 7 CA_105_2_86_7.txt 7-13 CA_106_2_87_7.txt 7-13 7210 -o CA_204_2_7210_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(205; 2, 7896, 7)  CA_205_2_7896_7.txt  `python3 programs/build.py pca 7 CA_91_2_63_7.txt 0-6 CA_121_2_128_7.txt 0-6 7896 -o CA_205_2_7896_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(207; 2, 8000, 7)  CA_207_2_8000_7.txt  `python3 programs/build.py pca 7 CA_93_2_64_7.txt 28-34 CA_121_2_128_7.txt 0-6 8000 -o CA_207_2_8000_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(209; 2, 8208, 7)  CA_209_2_8208_7.txt  `python3 programs/build.py pca 7 CA_95_2_66_7.txt 49-55 CA_121_2_128_7.txt 0-6 8208 -o CA_209_2_8208_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(210; 2, 8232, 7)  CA_210_2_8232_7.txt  `python3 programs/build.py pca 7 CA_105_2_86_7.txt 7-13 CA_112_2_100_7.txt 7-13 8232 -o CA_210_2_8232_7.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(187; 2, 752, 8)  CA_187_2_752_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_131_2_85_8.txt 56-63 752 -o CA_187_2_752_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(193; 2, 905, 8)  CA_193_2_905_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_137_2_102_8.txt 72,112,82,92,0,132,102,122 905 -o CA_193_2_905_8.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(195; 2, 913, 8)  CA_195_2_913_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_139_2_103_8.txt 122,102,72,0,112,82,132,92 913 -o CA_195_2_913_8.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(204; 2, 1135, 8)  CA_204_2_1135_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_148_2_128_8.txt 0-7 1135 -o CA_204_2_1135_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(207; 2, 1141, 8)  CA_207_2_1141_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_151_2_130_8.txt 7,26,16,56,46,36,66,76 1141 -o CA_207_2_1141_8.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(232; 2, 6457, 8)  CA_232_2_6457_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_176_2_727_8.txt 24-31 6457 -o CA_232_2_6457_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(233; 2, 6474, 8)  CA_233_2_6474_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_177_2_729_8.txt 24-31 6474 -o CA_233_2_6474_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(234; 2, 6504, 8)  CA_234_2_6504_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_178_2_732_8.txt 24-31 6504 -o CA_234_2_6504_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(235; 2, 6515, 8)  CA_235_2_6515_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_179_2_733_8.txt 0-7 6515 -o CA_235_2_6515_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(236; 2, 6521, 8)  CA_236_2_6521_8.txt  `python3 programs/build.py pca 8 CA_180_2_734_8.txt 0-7 CA_64_2_9_8.txt 0-7 6521 -o CA_236_2_6521_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(238; 2, 6553, 8)  CA_238_2_6553_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_182_2_738_8.txt 86-93 6553 -o CA_238_2_6553_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(239; 2, 6568, 8)  CA_239_2_6568_8.txt  `python3 programs/build.py pca 8 CA_64_2_9_8.txt 0-7 CA_183_2_740_8.txt 78-85 6568 -o CA_239_2_6568_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(240; 2, 6624, 8)  CA_240_2_6624_8.txt  `python3 programs/build.py pca 8 CA_121_2_81_8.txt 64-71 CA_127_2_83_8.txt 0-7 6624 -o CA_240_2_6624_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(242; 2, 6696, 8)  CA_242_2_6696_8.txt  `python3 programs/build.py pca 8 CA_121_2_81_8.txt 64-71 CA_129_2_84_8.txt 24-31 6696 -o CA_242_2_6696_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(247; 2, 7848, 8)  CA_247_2_7848_8.txt  `python3 programs/build.py pca 8 CA_121_2_81_8.txt 64-71 CA_134_2_98_8.txt 8-15 7848 -o CA_247_2_7848_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(249; 2, 8048, 8)  CA_249_2_8048_8.txt  `python3 programs/build.py pca 8 CA_120_2_80_8.txt 0-7 CA_137_2_102_8.txt 8-15 8048 -o CA_249_2_8048_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(250; 2, 8136, 8)  CA_250_2_8136_8.txt  `python3 programs/build.py pca 8 CA_121_2_81_8.txt 64-71 CA_137_2_102_8.txt 8-15 8136 -o CA_250_2_8136_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(260; 2, 10104, 8)  CA_260_2_10104_8.txt  `python3 programs/build.py pca 8 CA_148_2_128_8.txt 0-7 CA_120_2_80_8.txt 0-7 10104 -o CA_260_2_10104_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(261; 2, 10215, 8)  CA_261_2_10215_8.txt  `python3 programs/build.py pca 8 CA_121_2_81_8.txt 64-71 CA_148_2_128_8.txt 0-7 10215 -o CA_261_2_10215_8.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(170; 2, 109, 9)  CA_170_2_109_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_98_2_11_9.txt 72,51,14,4,34,55,21,44,65 109 -o CA_170_2_109_9.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(241; 2, 1026, 9)  CA_241_2_1026_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_169_2_104_9.txt 8-16 1026 -o CA_241_2_1026_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(250; 2, 1307, 9)  CA_250_2_1307_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_178_2_132_9.txt 119,141,97,108,174,0,163,152,130 1307 -o CA_250_2_1307_9.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(251; 2, 1317, 9)  CA_251_2_1317_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_179_2_133_9.txt 81,83,0,85,88,82,86,84,87 1317 -o CA_251_2_1317_9.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(253; 2, 1334, 9)  CA_253_2_1334_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_181_2_135_9.txt 106,161,150,0,128,172,117,95,139 1334 -o CA_253_2_1334_9.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(254; 2, 1344, 9)  CA_254_2_1344_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_182_2_136_9.txt 114,103,147,136,92,125,169,0,158 1344 -o CA_254_2_1344_9.txt`  [rows: pca_scan, pca_blocks_bound; record]
    CA(297; 2, 9792, 9)  CA_297_2_9792_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_225_2_988_9.txt 0-8 9792 -o CA_297_2_9792_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(298; 2, 9846, 9)  CA_298_2_9846_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_226_2_994_9.txt 0-8 9846 -o CA_298_2_9846_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(299; 2, 9855, 9)  CA_299_2_9855_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_227_2_995_9.txt 63-71 9855 -o CA_299_2_9855_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(301; 2, 9936, 9)  CA_301_2_9936_9.txt  `python3 programs/build.py pca 9 CA_229_2_1004_9.txt 54-62 CA_81_2_10_9.txt 0-8 9936 -o CA_301_2_9936_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(305; 2, 9999, 9)  CA_305_2_9999_9.txt  `python3 programs/build.py pca 9 CA_81_2_10_9.txt 0-8 CA_233_2_1011_9.txt 97-105 9999 -o CA_305_2_9999_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(308; 2, 10040, 9)  CA_308_2_10040_9.txt  `python3 programs/build.py generalized 9 CA_229_2_1004_9.txt CA_81_2_10_9.txt -o CA_308_2_10040_9.txt`  [no choices]
    CA(325; 2, 13203, 9)  CA_325_2_13203_9.txt  `python3 programs/build.py pca 9 CA_153_2_99_9.txt 0-8 CA_181_2_135_9.txt 18-26 13203 -o CA_325_2_13203_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(326; 2, 13293, 9)  CA_326_2_13293_9.txt  `python3 programs/build.py pca 9 CA_153_2_99_9.txt 0-8 CA_182_2_136_9.txt 9-17 13293 -o CA_326_2_13293_9.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(326; 2, 1994, 10)  CA_326_2_1994_10.txt  `python3 programs/build.py pca 10 CA_220_2_170_10.txt 132,163,208,59,118,146,191,149,177,194 CA_116_2_12_10.txt 78,9,58,50,37,65,91,63,24,104 1994 -o CA_326_2_1994_10.txt`  [rows: pca_blocks_bound, pca_blocks_bound; record]
    CA(327; 2, 2004, 10)  CA_327_2_2004_10.txt  `python3 programs/build.py disjoint 10 CA_116_2_12_10.txt 6,35,52,104 0-11 CA_220_2_170_10.txt 200,13,128,212,164 0-140,142-167 -o CA_327_2_2004_10.txt`  [rows: blocks clique, blocks drop; exact on rerun]
    CA(330; 2, 2210, 10)  CA_330_2_2210_10.txt  `python3 programs/build.py disjoint 10 CA_120_2_13_10.txt 0-7 0-12 CA_220_2_170_10.txt 13,152 0-169 -o CA_330_2_2210_10.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(335; 2, 2236, 10)  CA_335_2_2236_10.txt  `python3 programs/build.py disjoint 10 CA_120_2_13_10.txt 0-7 0-12 CA_225_2_172_10.txt 107,111 0-171 -o CA_335_2_2236_10.txt`  [rows: blocks clique, blocks clique; exact on rerun]
    CA(346; 2, 2527, 10)  CA_346_2_2527_10.txt  `python3 programs/build.py pca 10 CA_220_2_170_10.txt 132,163,208,59,118,146,191,149,177,194 CA_136_2_15_10.txt 135,120,0,15,30,45,60,75,90,105 2527 -o CA_346_2_2527_10.txt`  [rows: pca_blocks_bound, focused_blocks; record]
    CA(351; 2, 2553, 10)  CA_351_2_2553_10.txt  `python3 programs/build.py pca 10 CA_136_2_15_10.txt 135,120,0,15,30,45,60,75,90,105 CA_225_2_172_10.txt 209,131,182,174,201,166,139,158,123,217 2553 -o CA_351_2_2553_10.txt`  [rows: focused_blocks, pca_blocks_bound; record]
    CA(354; 2, 2582, 10)  CA_354_2_2582_10.txt  `python3 programs/build.py pca 10 CA_136_2_15_10.txt 135,120,0,15,30,45,60,75,90,105 CA_228_2_174_10.txt 146,194,222,132,149,191,177,163,208,118 2582 -o CA_354_2_2582_10.txt`  [rows: focused_blocks, pca_blocks_bound; record]
    CA(355; 2, 2697, 10)  CA_355_2_2697_10.txt  `python3 programs/build.py pca 10 CA_220_2_170_10.txt 132,163,208,59,118,146,191,149,177,194 CA_145_2_16_10.txt 0-9 2697 -o CA_355_2_2697_10.txt`  [rows: pca_blocks_bound, pca_scan; record]
    CA(352; 2, 1727, 11)  CA_352_2_1727_11.txt  `python3 programs/build.py pca 11 CA_242_2_145_11.txt 10-20 CA_121_2_12_11.txt 0-10 1727 -o CA_352_2_1727_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]
    CA(356; 2, 1738, 11)  CA_356_2_1738_11.txt  `python3 programs/build.py pca 11 CA_246_2_146_11.txt 21-31 CA_121_2_12_11.txt 0-10 1738 -o CA_356_2_1738_11.txt`  [rows: pca_scan, pca_scan; exact on rerun]

AI tools used: yes
