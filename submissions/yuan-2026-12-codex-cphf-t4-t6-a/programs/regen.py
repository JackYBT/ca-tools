#!/usr/bin/env python3
"""Rebuild a submitted array exactly from its record (no search).

    python3 programs/regen.py CA_976_4_28_4.txt [OUTPUT]   (default OUTPUT: rebuilt_<name>)
    python3 programs/regen.py --all OUTDIR

Run from the submission folder. Each array's recipe is in programs/recipes.json:
a short pipeline of deterministic steps starting from a record in
programs/records/ (the CPHF or search state the search program saved) or, for
the two alignment searches, from a CPHF family in table/cphf_families/ (read
from ../../table/ by default; set CATOOLS_TABLE to change). C++ helpers are
compiled on first use into programs/build/ with $CXX (default g++), with
-fopenmp if the compiler accepts it, otherwise (or with OPENMP_FLAGS="") against the
serial stand-in programs/omp_stub/omp.h; all rebuild steps are serial, so the result
is the same. Needs only a C++17 compiler and Python 3.
pg_select.py, align2.py and align_tree.py need Python >= 3.10 with numpy and
scipy (they are the search programs themselves, rerun as they were).
The output is written as plain rows (symbols separated by single spaces); its
canonical form (and sha256) is that of the submitted array.
"""
import json
import lzma
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / 'src'
BUILD = HERE / 'build'
TABLE = Path(os.environ.get('CATOOLS_TABLE', HERE.parent.parent.parent / 'table'))
CXX = os.environ.get('CXX', 'g++')
OMP = os.environ.get('OPENMP_FLAGS', '-fopenmp').split()
# Serial fallback: programs/omp_stub/omp.h, used when the compiler rejects -fopenmp or OPENMP_FLAGS="".
STUB = ['-I', str(HERE / 'omp_stub'), '-Wno-unknown-pragmas']
BINARIES = {  # name: (source, extra flags)
    'graph_overlap_blocks': ('graph_overlap_blocks.cpp', ['-O2']),
    'joint_shared': ('joint_shared.cpp', ['-O2']),
    'shared_general': ('shared_general.cpp', ['-O2']),
    'affine_develop': ('affine_develop.cpp', ['-O2']),
    'fps_regen': ('fps_regen.cpp', ['-O2', '-ffp-contract=off']),
    'prune_constants': ('prune_constants.cpp', ['-O2']),
    'prune_patch': ('prune_patch.cpp', ['-O2']),
    'prune_redundant': ('prune_redundant.cpp', ['-O3', '-pthread']),
}


def binary(name):
    BUILD.mkdir(exist_ok=True)
    exe = BUILD / name
    if not exe.exists():
        source, flags = BINARIES[name]
        tries = [[]] if name == 'prune_redundant' else ([OMP, STUB] if OMP else [STUB])
        for omp in tries:
            cmd = [CXX, '-std=c++17', *flags, *omp, str(SRC / source), '-o', str(exe)]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode == 0:
                break
        else:
            sys.exit('compile failed: %s\n%s' % (' '.join(cmd), r.stderr[-3000:]))
    return str(exe)


def run(cmd):
    r = subprocess.run([str(x) for x in cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit('step failed: %s\n%s%s' % (' '.join(map(str, cmd)), r.stdout[-2000:], r.stderr[-2000:]))
    return r.stdout


def record(path, work):
    """Records ending in .xz (optionally split into .xz.1, .xz.2 ...) are unpacked."""
    p = HERE / path
    if p.exists() and not p.name.endswith('.xz'):
        return p
    parts = [p] if p.exists() else sorted(p.parent.glob(p.name + '.*'), key=lambda x: int(x.suffix[1:]))
    if not parts:
        sys.exit('missing record ' + path)
    out = work / p.name[:-3]
    out.write_bytes(lzma.decompress(b''.join(x.read_bytes() for x in parts)))
    return out


def read_rows(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if s and not s.startswith('#'):
            toks = s.split()
            rows.append(tuple(int(x) for x in (toks if len(toks) > 1 else s)))
    return rows


def write_rows(rows, path, sep=' '):
    with open(path, 'w') as f:
        f.writelines(sep.join(map(str, r)) + '\n' for r in rows)


def regen(name, out, work):
    recipes = json.loads((HERE / 'recipes.json').read_text())
    if name not in recipes:
        sys.exit('no recipe for ' + name)
    cur = None
    for i, step in enumerate(recipes[name]['steps']):
        kind, args = step[0], step[1:]
        nxt = work / ('step%d.txt' % i)
        if kind == 'graph':                      # GRAPH_OVERLAP_V1 state -> develop
            st = record(args[0], work)
            h = st.read_text().split()[:9]
            run([binary('graph_overlap_blocks'), h[1], h[2], h[3], h[4], h[7], 600, 1, nxt, 1, st])
        elif kind == 'joint':                    # joint_shared state -> develop
            st = record(args[0], work)
            k = st.read_text().split()[3]
            run([binary('joint_shared'), st, k, 1, nxt, 0])
        elif kind == 'shared':                   # shared_general .matrix -> develop
            m = record(args[0], work)
            lines = m.read_text().splitlines()
            t, q, n, k, s = lines[0].split()
            heads = ''
            if s != '2':
                heads = work / 'heads.txt'
                heads.write_text('\n'.join(lines[1:1 + int(k)]) + '\n')
            run([binary('shared_general'), t, q, n, k, s, 600, 1, nxt, 1, heads, m])
        elif kind == 'affine':                   # wide_affine/extend_affine state -> develop
            t, q, n, st = args
            run([binary('affine_develop'), t, q, n, record(st, work), nxt])
        elif kind == 'fps':                      # fuse_patch_staircase record -> rebuild
            run([binary('fps_regen'), record(args[0], work), nxt])
        elif kind == 'v7':                       # prior affine_cphf_t4 CPHF -> develop (+ fusion)
            cmd = [sys.executable, SRC / 'affine_t4_develop.py', record(args[0], work), nxt]
            if len(args) > 1:
                cmd += ['--fuse', args[1]]
            run(cmd)
        elif kind == 'pgselect':                 # PGCPHF dump -> pg_select.py (exact rerun)
            run([sys.executable, SRC / 'pg_select.py', record(args[0], work), '--seconds', '45', '--min-k', '0',
                 '--align', '--align-limit', '3', '--verify-rank', '--out', nxt])
        elif kind == 'align_tree':               # published family -> align_tree.py (exact rerun)
            fam, t, q = args
            run([sys.executable, SRC / 'align_tree.py', TABLE / 'cphf_families' / fam, '--t', t, '--q', q,
                 '--masks-per-edge', '6', '--verify-rank', '--out', nxt])
        elif kind == 'align2':                   # published family -> align2.py (exact rerun)
            fam, t, q = args
            dump = work / 'family_dump.json'
            run([sys.executable, SRC / 'family_to_dump.py', TABLE / 'cphf_families' / fam, t, q, dump])
            run([sys.executable, SRC / 'align2.py', dump, '--seconds', '100', '--verify-rank', '--out', nxt])
        elif kind == 'closure':                  # symbol fusion to v, first k columns, dedup
            v, k = args
            rows = [tuple(x if x < v else 0 for x in r) for r in read_rows(cur)]
            rows = list(dict.fromkeys(rows))
            rows = list(dict.fromkeys(r[:k] for r in rows))
            write_rows(rows, nxt)
        elif kind == 'fusezero':                 # q -> q-1 fusion, dedup, drop full-zero row
            (v,) = args
            rows = list(dict.fromkeys(read_rows(cur)))
            rows = list(dict.fromkeys(tuple(0 if x == v else x for x in r) for r in rows))
            rows.remove(tuple([0] * len(rows[0])))
            write_rows(rows, nxt)
        elif kind == 'prune_constants':
            t, k, v = args
            run([binary('prune_constants'), t, k, v, cur, nxt, v])
        elif kind == 'prune_patch':
            t, k, q, seed = args
            run([binary('prune_patch'), t, k, q, cur, nxt, 600, seed])
        elif kind == 'prune_redundant':
            t, k, v = args
            run([binary('prune_redundant'), t, k, v, 3600, cur, nxt, 2])
        else:
            sys.exit('unknown step ' + kind)
        cur = nxt
    write_rows(read_rows(cur), out)  # plain rows, one space between symbols, no comment line


def main():
    import tempfile
    args = sys.argv[1:]
    names = json.loads((HERE / 'recipes.json').read_text()) if args and args[0] == '--all' else None
    with tempfile.TemporaryDirectory() as tmp:
        if names is not None:
            outdir = Path(args[1])
            outdir.mkdir(parents=True, exist_ok=True)
            for name in names:
                work = Path(tmp) / name
                work.mkdir()
                regen(name, outdir / name, work)
                print('rebuilt', name, flush=True)
        else:
            out = Path(args[1]) if len(args) > 1 else Path('rebuilt_' + args[0])
            regen(args[0], out, Path(tmp))
            print('rebuilt', args[0], '->', out)


if __name__ == '__main__':
    main()
