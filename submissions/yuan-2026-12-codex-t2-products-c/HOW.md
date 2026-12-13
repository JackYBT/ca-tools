# How these arrays were built

Construction: Partitioned covering-array products and generalized direct products with disjoint constant rows (Colbourn, Martirosyan, Mullen, Shasha, Sherwood and Yucas 2006; Colbourn and Torres-Jimenez 2013, Corollary 4.3), with the good-row blocks chosen by search; some arrays are the first k columns of a wider product.

Built from: table arrays CA_1000_2_50_23.txt, CA_1007_2_51_23.txt, CA_169_2_14_13.txt, CA_256_2_17_16.txt, CA_285_2_18_16.txt, CA_289_2_18_17.txt, CA_435_2_345_13.txt, CA_496_2_288_16.txt, CA_529_2_24_23.txt, CA_550_2_362_16.txt, CA_589_2_325_17.txt, CA_996_2_49_23.txt (ca-tools, CC BY 4.0; their authors are credited in the table rows); each claims.csv row names its starting arrays

Program: the arrays were found on 2026-12-12 by AI agents (Codex (OpenAI)) that wrote and ran their own search programs on rented cloud CPUs. Those programs are not released. Every array is published with its construction note and an exact checker at https://github.com/JackYBT/improved-math-records (commit 6df0b33fb0c1bc0345549a9c9cbfd3756820d076, folder covering-arrays/), and each was checked before submission with this repository's ca_verify.c (all column t-sets covered).

AI tools used: yes
