#!/usr/bin/env python3
"""Develop an affine CPHF over GF(p), p prime, into the strength-4 covering array
in exactly the row order written by affine_cphf_t4.cpp (an earlier Gemini run):
q constant rows, then for each CPHF row r, for (x1,x2,x3) != (0,0,0) in
lexicographic order (x3 fastest), for x0: value = x0 + pt0*x1 + pt1*x2 + pt2*x3.

python3 affine_t4_develop.py RECORD OUTPUT [--fuse v]

RECORD: first line 'q n k', then n lines of k points, each point written as
three digits a/b/c (the AG(3,q) coordinates). --fuse v maps symbols >= v to 0
and drops repeated rows keeping first occurrences (the symbol fusion used for
t4_k76_v6 and t4_k125_v6), writing rows as digit strings as the original run did."""
import sys
args = sys.argv[1:]
fuse = None
if '--fuse' in args:
    i = args.index('--fuse'); fuse = int(args[i + 1]); del args[i:i + 2]
rec, out = args
lines = [l.split() for l in open(rec) if l.strip() and not l.startswith('#')]
q, n, k = map(int, lines[0])
pts = [[tuple(int(x) for x in p.split('/')) for p in row] for row in lines[1:1 + n]]
rows = [tuple([x0] * k) for x0 in range(q)]
for r in range(n):
    for x1 in range(q):
        for x2 in range(q):
            for x3 in range(q):
                if x1 == x2 == x3 == 0:
                    continue
                for x0 in range(q):
                    rows.append(tuple((x0 + a * x1 + b * x2 + c * x3) % q for a, b, c in pts[r]))
with open(out, 'w') as f:
    if fuse is None:
        f.writelines(' '.join(map(str, row)) + '\n' for row in rows)
    else:
        fused = list(dict.fromkeys(tuple(0 if x >= fuse else x for x in row) for row in rows))
        f.writelines(''.join(map(str, row)) + '\n' for row in fused)
print(out, 'rows', len(rows) if fuse is None else len(fused))
