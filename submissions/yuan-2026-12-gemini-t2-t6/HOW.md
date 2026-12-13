# How these arrays were built

Construction: Per array (see the construction column of claims.csv): cover starters (Lobb, Colbourn, Danziger, Stevens and Torres-Jimenez 2012), products of Colbourn and Torres-Jimenez 2013 (Corollary 4.3), affine CPHF searches, and column extension of table arrays followed by local search.

Built from: table arrays CA_1000_2_50_23.txt, CA_1007_2_51_23.txt, CA_1131_2_82_24.txt, CA_117_2_111_7.txt, CA_168_2_15_12.txt, CA_18_2_52_3.txt, CA_199_2_18_12.txt, CA_210_2_19_12.txt, CA_312_2_226_12.txt, CA_337_2_20_16.txt, CA_340_2_197_13.txt, CA_340_2_21_16.txt, CA_353_2_21_17.txt, CA_360_2_21_18.txt, CA_438_2_39_15.txt, CA_555_3_11_7.txt, CA_965_2_43_23.txt, CA_973_2_44_23.txt, CA_981_2_47_23.txt, CA_989_2_48_23.txt, CA_996_2_49_23.txt (ca-tools, CC BY 4.0; their authors are credited in the table rows); each claims.csv row names its starting arrays

Program: the arrays were found on 2026-12-12 by AI agents (Gemini (Google)) that wrote and ran their own search programs on rented cloud CPUs. Those programs are not released. Every array is published with its construction note and an exact checker at https://github.com/JackYBT/improved-math-records (commit 6df0b33fb0c1bc0345549a9c9cbfd3756820d076, folder covering-arrays/), and each was checked before submission with this repository's ca_verify.c (all column t-sets covered).

AI tools used: yes
