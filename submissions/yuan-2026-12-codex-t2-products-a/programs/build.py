#!/usr/bin/env python3
"""Rebuild the strength-2 product arrays of this submission from table arrays.

Usage (from the submission folder; ingredient names are table/arrays file names):

  python3 programs/build.py pca V A ROWS_A B ROWS_B K [-o OUT] [--table DIR]
      Partitioned covering-array product (Colbourn, Martirosyan, Mullen, Shasha, Sherwood and Yucas 2006;
      Colbourn and Torres-Jimenez 2013).  ROWS_A / ROWS_B: the V rows of A / B (0-based, in this order) whose
      columns with V distinct symbols form the good part; K: number of product columns written (the first K).
  python3 programs/build.py disjoint V A ROWS_A COLS_A B ROWS_B COLS_B [-o OUT] [--table DIR]
      Generalized direct product with disjoint constant-row blocks (Colbourn and Torres-Jimenez 2013, Cor. 4.3):
      the s rows ROWS_A of A (restricted to COLS_A) are made constant 0..s-1, the r rows ROWS_B of B (restricted
      to COLS_B) constant s..s+r-1, and all of them are deleted.  N = N_A + N_B - s - r, k = |COLS_A| |COLS_B|.
  python3 programs/build.py generalized V A B [-o OUT] [--table DIR]
      The same with s = r = 1 and the first row of A and of B.
  python3 programs/build.py all RECIPES OUTDIR [SLUG] [--table DIR]
      Runs every line "slug<TAB>file<TAB>arguments" of RECIPES (programs/recipes.tsv), only those of SLUG
      when it is given, and writes OUTDIR/file.

Lists of rows or columns are comma separated; a-b means a, a+1, ..., b.  --table defaults to
../../table/arrays (the repository's table/arrays seen from submissions/<this folder>/); a file name may also
be given as a path relative to the repository root (table/constructions/...), then it is read from
--table/../../.  A name X.txt is read from X.txt.gz when only that exists (some table files are gzipped).
Lines starting with '#' and blank lines are skipped; a row may be one token of digits (v <= 10) or
space-separated symbols; '*' (don't care) is read as 0.  Output: one row per line, symbols separated by a space.
This is the construction code of the runs (programs build_pca_bulk.py, pca_products.py, make_pca_*.py,
make_disjoint.py, build_generalized*.py), with file handling and argument parsing put in one place.
"""
import gzip, os, sys

def parse_list(s):
    out = []
    for part in s.split(','):
        if '-' in part:
            a, b = part.split('-'); out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out

def read(name, table):
    p = name if os.path.isabs(name) else (os.path.join(table, '..', '..', name) if '/' in name else os.path.join(table, name))
    if not os.path.exists(p) and os.path.exists(p + '.gz'):
        p += '.gz'
    A = []
    with (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)) as f:
        for l in f:
            l = l.strip()
            if not l or l.startswith('#'):
                continue
            z = l.split()
            A.append([int(x) for x in z] if len(z) > 1 else [int(c) for c in l.replace('*', '0')])
    assert A and all(len(r) == len(A[0]) for r in A), name
    return A

def pca_normal(A, v, sel):
    """Rows sel first, good columns (sel rows pairwise distinct) first; per column the symbol of
    sel[i] becomes i (first appearance), the other symbols follow in increasing order."""
    n, k = len(A), len(A[0])
    assert len(sel) == v and len(set(sel)) == v
    good = [j for j in range(k) if len({A[i][j] for i in sel}) == v]
    gs = set(good)
    cols = good + [j for j in range(k) if j not in gs]
    rows = list(sel) + [i for i in range(n) if i not in set(sel)]
    maps = []
    for j in cols:
        seen = []
        for i in sel:
            if A[i][j] not in seen:
                seen.append(A[i][j])
        seen += [x for x in range(v) if x not in seen]
        maps.append({x: z for z, x in enumerate(seen)})
    B = [[maps[z][A[i][j]] for z, j in enumerate(cols)] for i in rows]
    assert all(B[i][j] == i for i in range(v) for j in range(len(good)))
    assert all(B[i][j] <= i for i in range(v) for j in range(len(good), k))
    return B, len(good)

def pca(v, a, ra, b, rb, k, table):
    A, ga = pca_normal(read(a, table), v, ra)
    B, gb = pca_normal(read(b, table), v, rb)
    ka, kb = len(A[0]), len(B[0])
    cols = ([(i, j, 0) for j in range(gb) for i in range(ga)]
            + [(i, j, 1) for j in range(gb) for i in range(ga, ka)]
            + [(i, j, 2) for j in range(gb, kb) for i in range(ga)])
    assert k <= len(cols), (k, len(cols))
    cols = cols[:k]
    out = [[r if t == 0 else A[r][i] if t == 1 else B[r][j] for i, j, t in cols] for r in range(v)]
    out += [[r[i] for i, j, t in cols] for r in A[v:]]
    out += [[r[j] for i, j, t in cols] for r in B[v:]]
    return out

def disjoint_normal(a, rows, cols, v, offset):
    maps = []
    for c in cols:
        syms = [a[i][c] for i in rows]
        assert len(syms) == len(set(syms))
        m = {x: offset + j for j, x in enumerate(syms)}
        remain = [x for x in range(v) if x not in m]
        targets = [x for x in range(v) if x not in m.values()]
        m.update(zip(remain, targets))
        assert len(set(m.values())) == v
        maps.append(m)
    rs = set(rows)
    return [[mp[r[c]] for c, mp in zip(cols, maps)] for i, r in enumerate(a) if i not in rs]

def disjoint(v, a, ra, ca, b, rb, cb, table):
    s, r = len(ra), len(rb)
    assert s + r <= v
    A = disjoint_normal(read(a, table), ra, ca, v, 0)
    B = disjoint_normal(read(b, table), rb, cb, v, s)
    ka, kb = len(ca), len(cb)
    return ([[row[i] for i in range(ka) for j in range(kb)] for row in A]
            + [[row[j] for i in range(ka) for j in range(kb)] for row in B])

def generalized(v, a, b, table):
    A, B = read(a, table), read(b, table)
    ka, kb = len(A[0]), len(B[0])
    for arr, target in [(A, 0), (B, 1)]:
        for j, x in enumerate(arr[0][:]):
            for r in arr:
                if r[j] == x:
                    r[j] = target
                elif r[j] == target:
                    r[j] = x
    return ([[x for _ in range(kb) for x in r] for r in A[1:]]
            + [[x for x in r for _ in range(ka)] for r in B[1:]])

def run(args, table):
    kind = args[0]
    if kind == 'pca':
        v, a, ra, b, rb, k = args[1:7]
        return pca(int(v), a, parse_list(ra), b, parse_list(rb), int(k), table)
    if kind == 'disjoint':
        v, a, ra, ca, b, rb, cb = args[1:8]
        return disjoint(int(v), a, parse_list(ra), parse_list(ca), b, parse_list(rb), parse_list(cb), table)
    if kind == 'generalized':
        v, a, b = args[1:4]
        return generalized(int(v), a, b, table)
    raise SystemExit('unknown construction ' + kind)

def write(rows, out):
    text = ''.join(' '.join(map(str, r)) + '\n' for r in rows)
    if out in (None, '-'):
        sys.stdout.write(text)
    else:
        with open(out, 'w') as f:
            f.write(text)

def main():
    argv = sys.argv[1:]
    table = os.path.join('..', '..', 'table', 'arrays')
    out = None
    if '--table' in argv:
        i = argv.index('--table'); table = argv[i + 1]; del argv[i:i + 2]
    if '-o' in argv:
        i = argv.index('-o'); out = argv[i + 1]; del argv[i:i + 2]
    if not argv:
        sys.exit(__doc__)
    if argv[0] == 'all':
        recipes, outdir = argv[1], argv[2]
        only = argv[3] if len(argv) > 3 else None
        os.makedirs(outdir, exist_ok=True)
        for line in open(recipes):
            if not line.strip() or line.startswith('#'):
                continue
            slug, name, cmd = line.rstrip('\n').split('\t')
            if only and slug != only:
                continue
            write(run(cmd.split(), table), os.path.join(outdir, name))
            print(name, flush=True)
        return
    write(run(argv, table), out)

if __name__ == '__main__':
    main()
