#!/usr/bin/env python3
"""regen.py: rebuild one array of this folder from its record in programs/records/.

Usage (from the submission folder):  python3 programs/regen.py programs/records/<name>.rec.gz <name>.txt
Options: --table DIR  folder of the table's array files (default ../../table/arrays)

The first word of the record says which rebuild program reads it:
  FPSREC   fps_regen.cpp   (CPHF + patch rows written by fps_v2)            compiled here on first use
  BINREC   bin_regen.cpp   (orbit words + patch rows of bin_orbit_t78910)   compiled here on first use
  LINCPHF  cphf_regen.py   (CPHF of affine_cphf_t3/t4, singer_cphf_v3, cphf_aff_tabu)
  LCDST    lcdst_regen.py  (cyclic cover starter of lcdst_v2/v3 + fixed-symbol rows)
A C++ compiler is needed for the first two (c++ -O2 -std=c++17).
"""
import gzip
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def build(name):
    exe = os.path.join(HERE, name)
    src = exe + '.cpp'
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        subprocess.run(['c++', '-O2', '-std=c++17', '-o', exe, src], check=True)
    return exe


def main():
    args = sys.argv[1:]
    extra = []
    if '--table' in args:
        i = args.index('--table'); extra = ['--table', args[i + 1]]; del args[i:i + 2]
    if len(args) != 2:
        sys.exit('usage: regen.py RECORD OUT [--table DIR]')
    rec, out = args
    data = gzip.open(rec).read() if rec.endswith('.gz') else open(rec, 'rb').read()
    head = next(l for l in data.decode().splitlines() if l.strip() and not l.startswith('#')).split()[0]
    with tempfile.NamedTemporaryFile('wb', suffix='.rec', delete=False) as f:
        f.write(data)
        tmp = f.name
    try:
        if head == 'FPSREC':
            cmd = [build('fps_regen'), tmp, out]
        elif head == 'BINREC':
            cmd = [build('bin_regen'), tmp, out]
        elif head == 'LINCPHF':
            cmd = [sys.executable, os.path.join(HERE, 'cphf_regen.py'), tmp, out]
        elif head == 'LCDST':
            cmd = [sys.executable, os.path.join(HERE, 'lcdst_regen.py'), tmp, out] + extra
        else:
            sys.exit('unknown record type ' + head)
        subprocess.run(cmd, check=True)
    finally:
        os.unlink(tmp)


if __name__ == '__main__':
    main()
