#!/usr/bin/env python3
"""lcdst_regen.py: rebuild a strength-2 covering array written by lcdst_v2 / lcdst_v3 from its record:
the cyclic cover starter (one vector of length k over g = v - s cyclic symbols 0..g-1 and s fixed
symbols g..v-1) that the search found, and the rows over the s fixed symbols that complete it.

Usage: python3 lcdst_regen.py RECORD [OUT] [--table DIR]
  DIR = folder of the table's array files (default ../../table/arrays, i.e. run from the
  submission folder); used only by FIXEDCA records.

Record format:
  LCDST <v> <k> <s>
  STARTER <x_0> ... <x_{k-1}>
  then either  FIXED <n>  followed by n rows of k symbols in 0..s-1
  or           FIXEDCA <table file> <n> <sha256>   (the first k columns of the n rows of that
               table array, as lcdst_v3 reads its optional fixed-symbol CA argument)

Rows written, exactly as lcdst_v2/v3 write them: for shift = 0..k-1, for d = 0..g-1, column c gets
x[(shift + c) mod k], plus d modulo g if it is a cyclic symbol (< g); then the n fixed-symbol rows
with every symbol y written as g + y.  N = k * g + n.
"""
import hashlib
import os
import sys


def main():
    args = [a for a in sys.argv[1:]]
    table = os.path.join('..', '..', 'table', 'arrays')
    if '--table' in args:
        i = args.index('--table'); table = args[i + 1]; del args[i:i + 2]
    if not args:
        sys.exit('usage: lcdst_regen.py RECORD [OUT] [--table DIR]')
    lines = [l.split() for l in open(args[0]) if l.strip() and not l.startswith('#')]
    assert lines[0][0] == 'LCDST'
    v, k, s = map(int, lines[0][1:4])
    g = v - s
    assert lines[1][0] == 'STARTER' and len(lines[1]) == k + 1
    x = [int(a) for a in lines[1][1:]]
    rows = []
    for shift in range(k):
        for d in range(g):
            rows.append([(x[(shift + c) % k] + d) % g if x[(shift + c) % k] < g else x[(shift + c) % k] for c in range(k)])
    h = lines[2]
    if h[0] == 'FIXED':
        n = int(h[1])
        extra = [[int(a) for a in l] for l in lines[3:3 + n]]
    elif h[0] == 'FIXEDCA':
        name, n, sha = h[1], int(h[2]), h[3]
        data = open(os.path.join(table, name), 'rb').read()
        got = hashlib.sha256(data).hexdigest()
        if got != sha:
            sys.exit('table file %s has sha256 %s, record expects %s' % (name, got, sha))
        extra = []
        for l in data.decode().splitlines():
            t = l.split()
            if not t or t[0].startswith('#'):
                continue
            extra.append([int(a) for a in t[:k]])
        assert len(extra) == n
    else:
        sys.exit('bad record')
    for e in extra:
        assert len(e) == k
        rows.append([g + a for a in e])
    out = open(args[1], 'w') if len(args) > 1 else sys.stdout
    for r in rows:
        out.write(' '.join(map(str, r)) + '\n')


if __name__ == '__main__':
    main()
