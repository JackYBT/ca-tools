#!/usr/bin/env python3
"""Convert a ca-tools CPHF family file (table/cphf_families/CPHF_n_k_q_t_*.txt:
one component per line, k column codes, each code = t base-q digits, least
significant first) to the PGCPHF_DUMP_V1 JSON that align2.py reads.
Usage: python3 family_to_dump.py FAMILY.txt t q OUT.json"""
import json, sys
path, t, q, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rows = [[int(x) for x in line.split()] for line in open(path) if line.strip() and not line.startswith('#')]
def digits(x):
    d = []
    for _ in range(t):
        d.append(x % q); x //= q
    return d
data = {"format": "PGCPHF_DUMP_V1", "t": t, "q": q, "k": len(rows[0]), "n": len(rows),
        "points": [digits(x) for x in range(q ** t)], "components": rows, "bad_tsets": []}
json.dump(data, open(out, 'w'))
