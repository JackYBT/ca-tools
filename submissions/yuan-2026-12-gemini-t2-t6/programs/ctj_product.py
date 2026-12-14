#!/usr/bin/env python3
"""ctj_product.py: Colbourn & Torres-Jimenez product of two strength-2 covering arrays
(C. J. Colbourn and J. Torres-Jimenez, Profiles of covering arrays of strength two,
J. Algorithms Comb. Optim. 1 (2013), Corollary 4.3): rows of A made pairwise disjoint and turned
into c1 constant rows, rows of B likewise into c2 constant rows (c1 + c2 <= v), the constant rows
dropped, then A repeated k2 times side by side and each column of B repeated k1 times:
CA(N1 - c1 + N2 - c2; 2, k1*k2, v).

The functions below are those of the run's build script, unchanged except that int.bit_count()
(Python >= 3.10) is written as _popcount() so that older Python 3 runs it too; the selection of
disjoint rows is deterministic, so the product is the same on every run.

Usage: python3 ctj_product.py v A cA B cB OUT [--table DIR]
  A, B: 'table:<file>'  an array of the table (read from DIR, default ../../table/arrays),
        '<path>'        an array file (e.g. one of this submission's own arrays),
        'oa:<p>'        the orthogonal array OA(p^2; 2, p+1, p) rows (x, x*c + y mod p),
        'oacut:<p>'     the same without its first column (p constant rows x = 0),
        'oax:<p>'       the same OA with the x column moved last: rows (x*c + y mod p, c = 0..p-1; x).
  cA, cB: number of disjoint rows to turn into constant rows (targets; the script reports what it got).
"""
import os, sys


def _popcount(x):
    return bin(x).count("1")


def read_ca(path, k, v):
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"): continue
            toks = s.split()
            if len(toks) == 1 and v <= 10 and len(toks[0]) == k and k > 1:
                toks = list(toks[0])
            row = [0 if x == "*" else int(x) for x in toks]
            assert len(row) == k
            rows.append(row)
    return rows

def find_max_disjoint_rows(rows, v, target):
    """Find up to `target` mutually-disjoint rows (differing in every column).
    Checks constant rows first, then greedy/branch-and-bound clique in compatibility graph."""
    N = len(rows)
    k = len(rows[0])
    # First check if there are already constant rows!
    const_idx = [i for i, r in enumerate(rows) if len(set(r)) == 1]
    if len(const_idx) >= target:
        return const_idx[:target]
    # Build adjacency bitsets of disjoint rows (only for rows compatible with something)
    # Two rows r1, r2 are disjoint iff r1[c] != r2[c] for all c
    adj = [0] * N
    for i in range(N):
        ri = rows[i]
        m = 0
        for j in range(i + 1, N):
            rj = rows[j]
            ok = True
            for c in range(k):
                if ri[c] == rj[c]:
                    ok = False
                    break
            if ok:
                m |= (1 << j)
        adj[i] |= m
        for j in range(i + 1, N):
            if (m >> j) & 1:
                adj[j] |= (1 << i)
    # Bron-Kerbosch / greedy max clique up to target
    best = list(const_idx)
    def expand(clique, cand_mask):
        nonlocal best
        if len(clique) > len(best):
            best = list(clique)
        if len(best) >= target:
            return
        if len(clique) + _popcount(cand_mask) <= len(best):
            return
        # Order by degree in cand_mask
        cm = cand_mask
        while cm:
            lsb = cm & -cm
            u = lsb.bit_length() - 1
            cm ^= lsb
            if len(clique) + _popcount(cm) + 1 <= len(best):
                return
            expand(clique + [u], cm & adj[u])
            if len(best) >= target:
                return
    # Start with const_idx or full search
    all_mask = (1 << N) - 1
    # Fast greedy first from each vertex with degree >= target - 1
    for i in range(N):
        if _popcount(adj[i]) + 1 >= target:
            clq = [i]
            cm = adj[i]
            while cm:
                # pick highest-degree in cm
                best_u, best_d = -1, -1
                tmp = cm
                while tmp:
                    lsb = tmp & -tmp
                    u = lsb.bit_length() - 1
                    tmp ^= lsb
                    d = _popcount(cm & adj[u])
                    if d > best_d:
                        best_d = d; best_u = u
                clq.append(best_u)
                cm &= adj[best_u]
            if len(clq) > len(best):
                best = clq
            if len(best) >= target:
                return best[:target]
    # Exact fallback if greedy didn't reach target
    if len(best) < target:
        cand = 0
        for i in range(N):
            if _popcount(adj[i]) + 1 >= max(len(best) + 1, 2):
                cand |= (1 << i)
        expand([], cand)
    return best[:target]

def permute_disjoint_to_const(rows, v, disjoint_idxs, start_sym):
    """Permute symbols in each column so disjoint_idxs become constant rows start_sym..start_sym+c-1,
    then remove those rows and return remaining rows."""
    k = len(rows[0])
    c = len(disjoint_idxs)
    drop = set(disjoint_idxs)
    maps = []
    for col in range(k):
        mapping = {}
        used_targets = set()
        for t, r_idx in enumerate(disjoint_idxs):
            sym = rows[r_idx][col]
            assert sym not in mapping, "Rows not mutually disjoint!"
            mapping[sym] = start_sym + t
            used_targets.add(start_sym + t)
        rem_src = [s for s in range(v) if s not in mapping]
        rem_dst = [s for s in range(v) if s not in used_targets]
        for a, b in zip(rem_src, rem_dst):
            mapping[a] = b
        maps.append(mapping)
    out = []
    for r_idx, row in enumerate(rows):
        if r_idx in drop: continue
        out.append([maps[col][row[col]] for col in range(k)])
    return out

def ctj_product(rowsA, cA_target, rowsB, cB_target, v):
    k1 = len(rowsA[0])
    k2 = len(rowsB[0])
    dA = find_max_disjoint_rows(rowsA, v, cA_target)
    c1 = len(dA)
    dB = find_max_disjoint_rows(rowsB, v, min(cB_target, v - c1))
    c2 = len(dB)
    assert c1 + c2 <= v
    A_rem = permute_disjoint_to_const(rowsA, v, dA, 0)
    B_rem = permute_disjoint_to_const(rowsB, v, dB, c1)
    prod = []
    for r in A_rem:
        prod.append(r * k2) # column (j, l) indexed as l*k1 + j
    for r in B_rem:
        row = []
        for val in r:
            row.extend([val] * k1)
        prod.append(row)
    return prod, c1, c2

def build_oa_prime(p):
    rows = []
    for x in range(p):
        for y in range(p):
            r = [x] + [(c * x + y) % p for c in range(p)]
            rows.append(r)
    return rows

def write_ca(path, rows):
    with open(path, "w") as f:
        for r in rows:
            f.write(" ".join(map(str, r)) + "\n")


def load(spec, v, table):
    if spec.startswith('table:'):
        p = os.path.join(table, spec[6:])
    elif spec.startswith('oa:'):
        return build_oa_prime(int(spec[3:]))
    elif spec.startswith('oacut:'):
        return [r[1:] for r in build_oa_prime(int(spec[6:]))]
    elif spec.startswith('oax:'):
        return [r[1:] + r[:1] for r in build_oa_prime(int(spec[4:]))]
    else:
        p = spec
    first = next(l for l in open(p) if l.strip() and not l.startswith('#'))
    toks = first.split()
    k = len(toks) if len(toks) > 1 else len(toks[0])
    return read_ca(p, k, v)


if __name__ == "__main__":
    args = sys.argv[1:]
    table = os.path.join('..', '..', 'table', 'arrays')
    if '--table' in args:
        i = args.index('--table'); table = args[i + 1]; del args[i:i + 2]
    if len(args) != 6:
        sys.exit(__doc__)
    v, sA, cA, sB, cB, outp = int(args[0]), args[1], int(args[2]), args[3], int(args[4]), args[5]
    rowsA = load(sA, v, table)
    rowsB = load(sB, v, table)
    prod, gotA, gotB = ctj_product(rowsA, cA, rowsB, cB, v)
    write_ca(outp, prod)
    print(f"BUILT N={len(prod)} k={len(prod[0])} v={v} (c1={gotA}, c2={gotB}) -> {outp}", flush=True)
