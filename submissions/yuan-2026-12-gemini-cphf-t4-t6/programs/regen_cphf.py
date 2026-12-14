#!/usr/bin/env python3
"""Rebuild a covering array exactly from a search record of cyclic_paws_staircase.cpp,
fuse_patch_staircase.cpp or singer_proj_cphf.cpp.

    python3 programs/regen_cphf.py programs/records/CA_1337_4_57_4.rec.gz [OUT.txt]

(OUT defaults to the record name without .rec.gz plus .txt, written in the current directory.)

A record holds the search output:
  * the CPHF: n rows x k columns, each entry the index of a point of AG(t-1,q) or PG(t-1,q) in the
    point list that the search program builds (Space::init of cyclic_paws_staircase/fuse_patch_staircase,
    or PG::init of singer_proj_cphf; both reproduced below);
  * the patch rows appended by the patcher (possibly none).
The array is the expansion of the CPHF, row for row as expand_space() of cyclic_paws_staircase.cpp
(and the row writer of singer_proj_cphf.cpp) writes it, followed by the patch rows.
Record format: '#' comment lines; 'points cps|singer'; 'geom aff|proj'; 't q n k'; n lines of k point
indices; 'patch R'; R lines of k symbols.
"""
import gzip, sys

MASK = (1 << 64) - 1

class RNG:  # xorshift64* as in the search programs
    def __init__(self, seed):
        self.s = seed if seed else 0x9e3779b97f4a7c15
    def next(self):
        x = self.s
        x ^= x >> 12; x ^= (x << 25) & MASK; x ^= x >> 27
        self.s = x
        return (x * 0x2545F4914F6CDD1D) & MASK
    def rand_int(self, n):
        return self.next() % n

def gf_tables(q):
    if q in (2, 3, 5, 7, 11, 13):
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        sub = [[(a - b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    else:
        p, m, poly = {4: (2, 2, [1, 1, 1]), 8: (2, 3, [1, 1, 0, 1]),
                      9: (3, 2, [1, 0, 1]), 16: (2, 4, [1, 1, 0, 0, 1])}[q]
        def to_v(x):
            v = []
            for _ in range(m):
                v.append(x % p); x //= p
            return v
        def from_v(v):
            x = 0
            for i in range(m - 1, -1, -1):
                x = x * p + v[i]
            return x
        vs = [to_v(i) for i in range(q)]
        add = [[0] * q for _ in range(q)]; sub = [[0] * q for _ in range(q)]; mul = [[0] * q for _ in range(q)]
        for i in range(q):
            for j in range(q):
                add[i][j] = from_v([(vs[i][k] + vs[j][k]) % p for k in range(m)])
                sub[i][j] = from_v([(vs[i][k] - vs[j][k]) % p for k in range(m)])
                pr = [0] * (2 * m)
                for a in range(m):
                    for b in range(m):
                        pr[a + b] = (pr[a + b] + vs[i][a] * vs[j][b]) % p
                for deg in range(2 * m - 1, m - 1, -1):
                    c = pr[deg]
                    if c:
                        for k in range(m + 1):
                            pr[deg - m + k] = (pr[deg - m + k] - c * poly[k]) % p
                mul[i][j] = from_v(pr[:m])
    inv = [0] * q
    for a in range(1, q):
        for b in range(1, q):
            if mul[a][b] == 1:
                inv[a] = b; break
    return add, sub, mul, inv

def point_list(which, geom, t, q):
    """Points in the order the search program enumerates them (Singer cycle of a primitive polynomial)."""
    add, sub, mul, inv = gf_tables(q)
    proj = geom == 'proj'
    dim = t if proj else t - 1
    ordr = q ** dim - 1
    L = ordr // (q - 1) if proj else ordr
    primes, tmp, p = [], ordr, 2
    while p * p <= tmp:
        if tmp % p == 0:
            primes.append(p)
            while tmp % p == 0: tmp //= p
        p += 1
    if tmp > 1: primes.append(tmp)
    def poly_mul(a, b, c):
        pr = [0] * 12
        for i in range(dim):
            for j in range(dim):
                pr[i + j] = add[pr[i + j]][mul[a[i]][b[j]]]
        for deg in range(2 * dim - 2, dim - 1, -1):
            cf = pr[deg]
            if not cf: continue
            for k in range(dim):
                pr[deg - dim + k] = sub[pr[deg - dim + k]][mul[cf][c[k]]]
        return pr[:dim]
    def pow_x(e, c):
        res = [1] + [0] * (dim - 1); base = [0, 1] + [0] * (dim - 2)
        while e > 0:
            if e & 1: res = poly_mul(res, base, c)
            base = poly_mul(base, base, c)
            e >>= 1
        return res
    one = [1] + [0] * (dim - 1)
    def primitive(c):
        if pow_x(ordr, c) != one: return False
        return all(pow_x(ordr // pr, c) != one for pr in primes)
    c = None
    if which == 'cps':
        rng = RNG((135792468 + t * 1000 + q * 13 + (1 if proj else 0)) & MASK)
        for _ in range(300000):
            cc = [1 + rng.rand_int(q - 1)] + [rng.rand_int(q) for _ in range(1, dim)]
            if primitive(cc): c = cc; break
    elif which == 'singer':
        assert proj
        rng = RNG((123456789 + t * 1000 + q) & MASK)
        for tries in range(200000):
            if tries < 5000:
                cc = [1 + tries % (q - 1)]
                x = tries // (q - 1)
                for _ in range(1, t):
                    cc.append(x % q); x //= q
            else:
                cc = [1 + rng.rand_int(q - 1)] + [rng.rand_int(q) for _ in range(1, t)]
            if primitive(cc): c = cc; break
    assert c is not None
    pts = []
    v = [1] + [0] * (dim - 1)
    for _ in range(L):
        pts.append(tuple(v))
        top = v[dim - 1]
        nv = [sub[0][mul[c[0]][top]]] + [sub[v[j - 1]][mul[c[j]][top]] for j in range(1, dim)]
        v = nv
    if not proj: pts.append(tuple([0] * dim))
    return pts, (add, sub, mul, inv)

def expand(which, geom, t, q, M, k):
    pts, (add, sub, mul, inv) = point_list(which, geom, t, q)
    n = len(M)
    qt = q ** t; Psub = qt // q
    rows = []
    def lin(vec, xv, lo, hi):
        s = 0
        for d in range(lo, hi):
            s = add[s][mul[vec[d]][xv[d]]]
        return s
    def digits(xi, cnt):
        out = []
        for _ in range(cnt):
            out.append(xi % q); xi //= q
        return out
    if geom == 'aff':
        for x0 in range(q): rows.append([x0] * k)
        for r in range(n):
            P = [pts[i] for i in M[r]]
            for xi in range(1, Psub):
                xv = digits(xi, t - 1)
                base = [lin(P[c], xv, 0, t - 1) for c in range(k)]
                for x0 in range(q):
                    rows.append([add[x0][b] for b in base])
        return rows
    L = len(pts)
    def dot(a, b):
        s = 0
        for i in range(t): s = add[s][mul[a[i]][b[i]]]
        return s
    miss = []
    for r in range(n):
        y_found = -1
        for y in range(L):
            if all(dot(pts[y], pts[i]) != 0 for i in M[r]):
                y_found = y; break
        miss.append(y_found)
    n_aff = sum(1 for y in miss if y >= 0)
    if n_aff >= 2:
        for x0 in range(q): rows.append([x0] * k)
    else:
        rows.append([0] * k)
    for r in range(n):
        P = [pts[i] for i in M[r]]
        if n_aff >= 2 and miss[r] >= 0:
            yv = pts[miss[r]]
            Bm = [list(yv)] + [[0] * t for _ in range(t - 1)]
            pc = next(j for j in range(t) if yv[j])
            br = 1
            for j in range(t):
                if j != pc: Bm[br][j] = 1; br += 1
            rv = []
            for pv in P:
                iv = inv[dot(pv, Bm[0])]
                rv.append([1] + [mul[dot(pv, Bm[b])][iv] for b in range(1, t)])
            for xi in range(1, Psub):
                xv = [0] + digits(xi, t - 1)
                base = [lin(rv[c], xv, 1, t) for c in range(k)]
                for x0 in range(q):
                    rows.append([add[x0][b] for b in base])
        else:
            for xi in range(1, qt):
                xv = digits(xi, t)
                rows.append([lin(P[c], xv, 0, t) for c in range(k)])
    return rows

def main():
    path = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else path.rsplit('/', 1)[-1].replace('.rec.gz', '').replace('.rec', '') + '.txt'
    op = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    with op as f:
        lines = [l for l in f if l.strip() and not l.startswith('#')]
    which = lines[0].split()[1]; geom = lines[1].split()[1]
    t, q, n, k = map(int, lines[2].split())
    M = [list(map(int, lines[3 + r].split())) for r in range(n)]
    assert all(len(row) == k for row in M)
    R = int(lines[3 + n].split()[1])
    patch = [list(map(int, l.split())) for l in lines[4 + n:4 + n + R]]
    assert len(patch) == R and all(len(row) == k and all(0 <= x < q for x in row) for row in patch)
    rows = expand(which, geom, t, q, M, k) + patch
    with open(out, 'w') as f:
        for row in rows:
            f.write(' '.join(map(str, row)) + '\n')
    print(f'{out}: CA({len(rows)}; {t}, {k}, {q}) = expansion of a {n} x {k} CPHF ({geom}) + {R} patch rows')

if __name__ == '__main__':
    main()
