#!/usr/bin/env python3
"""cphf_regen.py: rebuild a covering array written by affine_cphf_t3, affine_cphf_t4,
singer_cphf_v3 or cphf_aff_tabu from its record, the covering perfect hash family (CPHF) the
search found, one point of AG(dim, q) or PG(dim-1, q) per (CPHF row, column), given by its
coordinates exactly as those programs use them.

Usage: python3 cphf_regen.py RECORD [OUT]

Record format (lines starting with '#' are comments):
  LINCPHF <aff|proj> <lex|rlex> <q> <dim> <nrows> <k>
  then nrows lines of k tokens; token = the coordinates a_1:a_2:...:a_dim of one point
  optional last line:  FUSE <v>   (map symbols >= v to 0 and drop repeated rows, first kept)

Rows written, as in the programs:
  aff : the q constant rows x0 = 0..q-1, then for each CPHF row r, for each nonzero
        u in GF(q)^dim, for x0 = 0..q-1:  value(c) = x0 + sum_i a_i(r,c) * u_i
  proj: one all-zero row, then for each r, for each nonzero u in GF(q)^dim:
        value(c) = sum_i a_i(r,c) * u_i
  'lex' enumerates u with u_1 slowest (affine_cphf_t3/t4, singer_cphf_v3: nested loops),
  'rlex' with u_1 fastest (cphf_aff_tabu: u = base-q digits of 1..q^dim-1, low digit first).
GF(q) is built exactly as in those programs: integers mod q for prime q; for q = 4, 8, 9, 16
polynomials over GF(p) modulo x^2+x+1, x^3+x+1, x^2+1, x^4+x+1, element = sum c_i p^i.
"""
import sys
from itertools import product

POLY = {4: (2, [1, 1, 1]), 8: (2, [1, 1, 0, 1]), 9: (3, [1, 0, 1]), 16: (2, [1, 1, 0, 0, 1]), 25: (5, [2, 0, 1])}


def gf_tables(q):
    if q in POLY:
        p, poly = POLY[q]
        m = len(poly) - 1
        vec = lambda x: [(x // p ** i) % p for i in range(m)]
        num = lambda v: sum(c * p ** i for i, c in enumerate(v))
        add = [[num([(a + b) % p for a, b in zip(vec(i), vec(j))]) for j in range(q)] for i in range(q)]
        mul = [[0] * q for _ in range(q)]
        for i in range(q):
            for j in range(q):
                pr = [0] * (2 * m)
                for a, ca in enumerate(vec(i)):
                    for b, cb in enumerate(vec(j)):
                        pr[a + b] = (pr[a + b] + ca * cb) % p
                for deg in range(2 * m - 1, m - 1, -1):
                    c = pr[deg]
                    if c:
                        for kk in range(m + 1):
                            pr[deg - m + kk] = (pr[deg - m + kk] - c * poly[kk] % p + p) % p
                mul[i][j] = num(pr[:m])
        return add, mul
    add = [[(a + b) % q for b in range(q)] for a in range(q)]
    mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    return add, mul


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: cphf_regen.py RECORD [OUT]")
    lines = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
    h = lines[0]
    assert h[0] == 'LINCPHF', 'bad record header'
    kind, order, q, dim, nrows, k = h[1], h[2], int(h[3]), int(h[4]), int(h[5]), int(h[6])
    M = [[tuple(int(x) for x in tok.split(':')) for tok in lines[1 + r]] for r in range(nrows)]
    assert all(len(row) == k for row in M)
    fuse = None
    for l in lines[1 + nrows:]:
        if l[0] == 'FUSE':
            fuse = int(l[1])
    add, mul = gf_tables(q)
    us = list(product(range(q), repeat=dim))          # lex: u_1 slowest
    if order == 'rlex':
        us = [tuple(reversed(u)) for u in us]           # u_1 fastest
    us = [u for u in us if any(u)]
    rows = []
    if kind == 'aff':
        rows += [[x0] * k for x0 in range(q)]
    else:
        rows.append([0] * k)
    for r in range(nrows):
        for u in us:
            base = []
            for c in range(k):
                s = 0
                for a, ui in zip(M[r][c], u):
                    s = add[s][mul[a][ui]]
                base.append(s)
            if kind == 'aff':
                for x0 in range(q):
                    rows.append([add[x0][b] for b in base])
            else:
                rows.append(base)
    if fuse is not None:
        seen, out = set(), []
        for row in rows:
            row = tuple(0 if x >= fuse else x for x in row)
            if row not in seen:
                seen.add(row)
                out.append(row)
        rows = out
    f = open(sys.argv[2], 'w') if len(sys.argv) > 2 else sys.stdout
    for row in rows:
        f.write(' '.join(map(str, row)) + '\n')


if __name__ == '__main__':
    main()
