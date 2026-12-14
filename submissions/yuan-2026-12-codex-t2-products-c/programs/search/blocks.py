#!/usr/bin/env python3
"""Row blocks of a table array for the products in build.py (the per-file code of the runs' find_full_cliques.py,
drop_overlap.py and the LCDST row choice, with the network download and the batch loop removed).

  python3 programs/search/blocks.py clique FILE V [--table DIR]
      Largest set of rows (at most V) that are pairwise different in every column, by a branch and bound over
      bit masks with a 0.08 s time limit (find_full_cliques.py).  Prints the rows; a disjoint block of s rows
      with all columns is the first s of them.
  python3 programs/search/blocks.py drop FILE V [--table DIR]
      For every block size d <= V, rows that are pairwise different on as many columns as possible, greedily
      grown from the 4 best row pairs and from the first two clique rows (drop_overlap.py).  Prints
      d, number of columns, rows, columns.
  python3 programs/search/blocks.py lcdst FILE V [--table DIR]
      For an array whose rows q*k.. use only symbols >= q (a fixed-symbol LCDST array, Lobb, Colbourn, Danziger,
      Stevens and Torres-Jimenez 2012): the best V rows made of q rows rot, rot+k, ..., rot+(q-1)k and V-q
      consecutive rows of the tail, by exhaustive scan (the run's inline LCDST step).  Prints good, rows.
FILE is a table/arrays file name (read from --table, default ../../table/arrays), '*' is read as 0.
"""
import os, sys, time, heapq
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from build import read

def clique(a, v):
    n = len(a); k = len(a[0]); full = (1 << n) - 1
    same = [0] * n
    for c in range(k):
        masks = [0] * v
        for i, r in enumerate(a): masks[r[c]] |= 1 << i
        for i, r in enumerate(a): same[i] |= masks[r[c]]
    adj = [full ^ m for m in same]; st = {'best': [], 'timed': False}; end = time.monotonic() + 0.08
    def expand(cl, Pm):
        if time.monotonic() > end: st['timed'] = True; return
        if len(cl) + bin(Pm).count('1') <= len(st['best']): return
        if len(cl) > len(st['best']): st['best'] = cl[:]
        if len(st['best']) >= v: return
        while Pm:
            bit = Pm & -Pm; x = bit.bit_length() - 1; Pm ^= bit
            expand(cl + [x], Pm & adj[x])
            if len(st['best']) >= v or st['timed']: return
    expand([], full)
    return st['best'], st['timed']

def drop(a, v, cl):
    n = len(a); k = len(a[0])
    planes = []
    for r in a:
        pl = [0] * ((v - 1).bit_length())
        for c, x in enumerate(r):
            for b in range(len(pl)):
                if x >> b & 1: pl[b] |= 1 << c
        planes.append(pl)
    def diff(i, j):
        m = 0
        for x, y in zip(planes[i], planes[j]): m |= x ^ y
        return m
    full = (1 << k) - 1; best = {1: {'k': k, 'rows': [0], 'cols': list(range(k))}}
    top = []
    for i in range(n):
        for j in range(i):
            mask = diff(i, j); score = bin(mask).count('1'); it = (score, i, j, mask)
            if len(top) < 4: heapq.heappush(top, it)
            elif it > top[0]: heapq.heapreplace(top, it)
    seeds = [([i, j], m) for _, i, j, m in top]
    if len(cl) >= 2: seeds.append((cl[:2], full))
    for selected, mask in seeds:
        while True:
            d = len(selected); score = bin(mask).count('1')
            if d not in best or score > best[d]['k']: best[d] = {'k': score, 'rows': selected[:], 'cols': [i for i in range(k) if mask >> i & 1]}
            if d >= v: break
            winner = None; winning = -1; winmask = 0
            for ri in range(n):
                if ri in selected: continue
                m = mask
                for ci in selected: m &= diff(ri, ci)
                sc = bin(m).count('1')
                if sc > winning: winning = sc; winner = ri; winmask = m
            if winning < 2: break
            selected = selected + [winner]; mask = winmask
    return best

def lcdst(A, v):
    n = len(A); k = len(A[0])
    qs = [q for q in range(1, v) if q * k < n and all(x >= q for row in A[q * k:] for x in row)]
    if not qs: return None
    q = max(qs); f = v - q; start = q * k; best = 0; br = None; span = n - start
    for rot in range(k):
        reg = [rot + b * k for b in range(q)]
        good = [c for c in range(k) if len({A[r][c] for r in reg}) == q]
        for first in range(span - f + 1):
            rows = reg + list(range(start + first, start + first + f)); g = sum(len({A[r][c] for r in rows}) == v for c in good)
            if g > best: best = g; br = rows
    return best, br

def main():
    argv = sys.argv[1:]; table = os.path.join('..', '..', 'table', 'arrays')
    if '--table' in argv:
        i = argv.index('--table'); table = argv[i + 1]; del argv[i:i + 2]
    if len(argv) != 3: sys.exit(__doc__)
    cmd, f, v = argv[0], argv[1], int(argv[2]); a = read(f, table)
    if cmd == 'clique':
        cl, timed = clique(a, v); print(','.join(map(str, cl)), 'timed' if timed else 'complete')
    elif cmd == 'drop':
        cl, _ = clique(a, v)
        for d, b in sorted(drop(a, v, cl).items()):
            print(d, b['k'], ','.join(map(str, b['rows'])), ','.join(map(str, b['cols'])))
    elif cmd == 'lcdst':
        r = lcdst(a, v); print('none' if r is None else f"{r[0]} {','.join(map(str, r[1]))}")
    else:
        sys.exit(__doc__)

if __name__ == '__main__':
    main()
