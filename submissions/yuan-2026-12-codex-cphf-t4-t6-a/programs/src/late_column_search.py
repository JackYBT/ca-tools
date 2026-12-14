#!/usr/bin/env python3
"""Last bounded repair sweep over competitive, inexpensive prior rank witnesses."""
from __future__ import annotations
import concurrent.futures as cf
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import subprocess
import threading
import time
from zoneinfo import ZoneInfo
from check_daemon_v2 import check_cost

ROOT = Path(__file__).resolve().parent.parent
os.chdir(ROOT)
END = dt.datetime(2026, 12, 13, 4, 31, tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
LOCK = threading.Lock()


def event(**data: object) -> None:
    with LOCK:
        print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(), json.dumps(data), flush=True)


def main() -> None:
    table = json.loads(Path('kit/records.json').read_text())['tables']
    base = [tuple(map(int, line.split()[:4])) for line in Path('kit/BASELINE.tsv').read_text().splitlines()
            if line.strip() and not line.startswith('#')]
    proven = {}
    for p in Path('receipts').glob('v2_*.check.json'):
        r = json.loads(p.read_text())
        if r.get('status') == 'VALID' and r.get('returncode') == 0:
            proven[r['case']] = min(proven.get(r['case'], 10 ** 20), r['N'])
    choices = []
    for p in Path('inputs/prior_graph').glob('*.state'):
        h = p.open().readline().split()
        if len(h) != 9 or h[0] != 'GRAPH_OVERLAP_V1' or not 0 < int(h[8]) <= 100:
            continue
        t, q, n, k, _, edges = map(int, h[1:7])
        N = n * (q ** t - q) + q - edges * (q * q - q)
        case = f't{t}_k{k}_v{q}'
        public = next((r['N'] for r in table[f't{t}_v{q}']['rows'] if r['k'] >= k), 0)
        own = min((z for a, b, c, z in base if a == t and c == q and b >= k), default=10 ** 20)
        bit, cost = check_cost(t, k, q, N)
        eta = cost * (3.5e-8 if bit else 7e-8)
        if N < min(public, own, proven.get(case, 10 ** 20)) and eta < 180:
            choices.append((case in proven, int(h[8]), eta, case, t, q, n, k, h[7], p))
    event(action='LATE_COLUMN_START', states=len(choices))

    def run(item: tuple) -> None:
        _, miss, _, case, t, q, n, k, graph, parent = item
        budget = min(15, END - time.time())
        if budget < 1:
            return
        digest = hashlib.sha256(parent.read_bytes()).hexdigest()
        output = Path('staging') / (case + '__late_column_' + graph + '_src' + digest[:16] + '.txt')
        log = Path('logs') / (output.stem + '.log')
        cap = 0 if t == 4 and q <= 5 else 48
        with log.open('w') as stream:
            try:
                r = subprocess.run(['bin/complete_column_v3', str(t), str(q), str(n), str(k), graph,
                                    str(budget), str(output), str(parent), str(int(digest[:12], 16)),
                                    str(cap), '-1', '0'], stdout=stream, stderr=subprocess.STDOUT,
                                   timeout=budget + 3)
            except subprocess.TimeoutExpired:
                event(action='LATE_COLUMN_TIMEOUT', case=case)
                return
        event(action='LATE_COLUMN_END', case=case, previous_misses=miss, returncode=r.returncode,
              candidate=output.exists(), tail=log.read_text().splitlines()[-2:])

    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(run, sorted(choices, key=lambda x: (x[0], x[1], x[2], x[3]))))
    event(action='LATE_COLUMN_COMPLETE')


if __name__ == '__main__':
    main()
