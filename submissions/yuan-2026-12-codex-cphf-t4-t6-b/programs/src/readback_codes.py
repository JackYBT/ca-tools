#!/usr/bin/env python3
"""Read the CPHF back from a FUSED array written by fuse_patch_staircase.cpp.

python3 readback_codes.py ARRAY t q v N_BASE > codes.txt

The engine expands each CPHF row into a linear code of dimension t over GF(q)
(plus the q constant rows), maps the symbols >= v to 0, then sorts and
deduplicates; patch rows follow the first N_BASE rows. Symbols 1..v-1 are
therefore exact and 0 is ambiguous. This finds every code from rows whose
first m entries are exact, then solves each further column from the exact
entries, and finally checks that the union of the codes, fused, sorted and
deduplicated, equals the first N_BASE rows exactly. Output: the CONST flag
and one t x k generator matrix per code (the "form codes" part of a record).
Only the field tables of the engine are needed (q prime, or 4, 8, 9, 16, 25
with the engine's polynomials). Deterministic (fixed random seed).
"""
import random
import sys

POLY = {4: (2, 2, [1, 1, 1]), 8: (2, 3, [1, 1, 0, 1]), 9: (3, 2, [1, 0, 1]),
        16: (2, 4, [1, 1, 0, 0, 1]), 25: (5, 2, [2, 0, 1])}


def field(q):
    if q not in POLY:
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    else:
        p, m, poly = POLY[q]
        vec = lambda x: [(x // p ** i) % p for i in range(m)]
        num = lambda v: sum(c * p ** i for i, c in enumerate(v))
        add = [[num([(x + y) % p for x, y in zip(vec(a), vec(b))]) for b in range(q)] for a in range(q)]
        mul = [[0] * q for _ in range(q)]
        for a in range(q):
            for b in range(q):
                pr = [0] * (2 * m)
                for i, x in enumerate(vec(a)):
                    for j, y in enumerate(vec(b)):
                        pr[i + j] = (pr[i + j] + x * y) % p
                for deg in range(2 * m - 1, m - 1, -1):
                    c = pr[deg]
                    if c:
                        for kk in range(m + 1):
                            pr[deg - m + kk] = (pr[deg - m + kk] - c * poly[kk]) % p
                mul[a][b] = num(pr[:m])
    neg = [next(b for b in range(q) if add[a][b] == 0) for a in range(q)]
    inv = [0] + [next(b for b in range(1, q) if mul[a][b] == 1) for a in range(1, q)]
    return add, mul, neg, inv


def main():
    path, t, q, v, nbase = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    add, mul, neg, inv = field(q)
    rows = []
    for line in open(path):
        s = line.strip()
        if s and not s.startswith('#'):
            rows.append(tuple(int(x) for x in s.split()))
    base = rows[:nbase]
    k = len(base[0])
    rng = random.Random(12345)

    def rref(vectors):
        a = [list(x) for x in vectors]
        piv = []
        r = 0
        for c in range(len(a[0])):
            p = next((i for i in range(r, len(a)) if a[i][c]), None)
            if p is None:
                continue
            a[r], a[p] = a[p], a[r]
            iv = inv[a[r][c]]
            a[r] = [mul[iv][x] for x in a[r]]
            for i in range(len(a)):
                if i != r and a[i][c]:
                    f = a[i][c]
                    a[i] = [add[x][neg[mul[f][y]]] for x, y in zip(a[i], a[r])]
            piv.append(c)
            r += 1
            if r == len(a):
                break
        return a[:r], piv

    def in_span(basis, piv, x):
        y = list(x)
        for b, c in zip(basis, piv):
            f = y[c]
            if f:
                y = [add[u][neg[mul[f][w]]] for u, w in zip(y, b)]
        return not any(y)

    m = 2 * t
    # A genuine code has about q^t*(fraction of exact entries)^m exact rows on
    # the m chosen columns; spans mixing two codes meet each in a smaller
    # subspace and are rejected.
    expected = q ** t * ((v - 1) / q) ** m

    def attempt(cols):
        proj = lambda r: tuple(r[c] for c in cols)
        exact = sorted({proj(r) for r in base if all(proj(r))})
        codes = []
        covered = set()
        trials = 0
        while len(covered) < len(exact) and trials < 20000:
            trials += 1
            basis, piv = rref(rng.sample(exact, t))
            if len(basis) < t or any(b == basis for b, _ in codes):
                continue
            members = [x for x in exact if in_span(basis, piv, x)]
            if len(members) < expected / 2 or all(x in covered for x in members):
                continue
            codes.append((basis, piv))
            covered.update(members)
        if len(covered) < len(exact):
            return None
        full = {}
        for r in base:
            if all(proj(r)):
                full.setdefault(proj(r), []).append(r)
        gens = []
        for basis, piv in codes:
            eqs = []
            for pre, lst in full.items():
                if in_span(basis, piv, pre):
                    lam = [pre[c] for c in piv]  # RREF coordinates
                    eqs.extend((lam, r) for r in lst)
            G = [[0] * k for _ in range(t)]
            for c in range(k):
                sel = [(lam, r[c]) for lam, r in eqs if r[c]]
                best = None
                for _ in range(40):
                    if len(sel) < t:
                        break
                    red, pv = rref([lam + [val] for lam, val in rng.sample(sel, min(len(sel), 3 * t))])
                    if len(pv) != t or pv[-1] == t:
                        continue
                    g = [row[t] for row in red]
                    score = 0
                    for lam, r in eqs:
                        val = _dot(lam, g, add, mul)
                        score += val == r[c] or (r[c] == 0 and val >= v)
                    if best is None or score > best[0]:
                        best = (score, g)
                if best is None or best[0] < len(eqs):
                    return None
                for j in range(t):
                    G[j][c] = best[1][j]
            gens.append(G)
        return gens

    gens = None
    for _ in range(20):
        gens = attempt(sorted(rng.sample(range(k), m)))
        if gens:
            break
    if not gens:
        sys.exit('readback failed')
    # Verify: union of all codes (with or without constant rows), fused, sorted.
    def build(const):
        out = set()
        for G in gens:
            for code in range(q ** t):
                y = [(code // q ** j) % q for j in range(t)]
                row = [0] * k
                for j in range(t):
                    if y[j]:
                        row = [add[a][mul[y[j]][b]] for a, b in zip(row, G[j])]
                out.add(tuple(x if x < v else 0 for x in row))
        if const:
            for a in range(q):
                out.add(tuple([a if a < v else 0] * k))
        return sorted(out)
    target = list(base)
    for const in (0, 1):
        if build(const) == target:
            print('# read back from the first %d rows of the array; %d codes' % (nbase, len(gens)))
            print('form codes %d' % const)
            for G in gens:
                for row in G:
                    print(' '.join(map(str, row)))
            return
    sys.exit('union of recovered codes does not reproduce the base rows')


def _dot(lam, g, add, mul):
    s = 0
    for a, b in zip(lam, g):
        s = add[s][mul[a][b]]
    return s


if __name__ == '__main__':
    main()
