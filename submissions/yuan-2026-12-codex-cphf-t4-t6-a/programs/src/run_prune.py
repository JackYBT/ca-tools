"""Try exact row deletion on best local arrays, including strict-bound ties."""
from __future__ import annotations
import datetime as dt
import json
from pathlib import Path
import re
import subprocess
import time
ROOT=Path(__file__).resolve().parent.parent
CASE=re.compile(r'^(t(\d+)_k(\d+)_v(\d+))(?:__|\.txt$)')
records=json.loads((ROOT/'kit/records.json').read_text())['tables']
baseline=[tuple(map(int,x.split()[:4])) for x in (ROOT/'kit/BASELINE.tsv').read_text().splitlines() if x and not x.startswith('#')]
def bound(t:int,k:int,v:int)->int:
    live=next((int(x['N']) for x in records[f't{t}_v{v}']['rows'] if x['k']>=k),0)
    own=min([N for T,K,V,N in baseline if T==t and V==v and K>=k] or [10**18])
    return min(live,own)
best={}
for folder in ('checked','staging'):
 for p in (ROOT/folder).glob('*.txt'):
    if '__closure_' in p.name or '__prune_' in p.name:continue
    m=CASE.match(p.name)
    if not m:continue
    case,t,k,v=m[1],int(m[2]),int(m[3]),int(m[4])
    if not 4<=t<=6 or v>9:continue
    N=sum(bool(x.strip()) and not x.lstrip().startswith(b'#') for x in p.read_bytes().splitlines())
    if N>min(30000,bound(t,k,v)):continue
    record=(N,k,t,v,str(p))
    if case not in best or record<best[case]:best[case]=record
print('PRUNE_SELECTED',len(best),flush=True)
stop=dt.datetime(2026,12,13,4,25,tzinfo=dt.timezone.utc).timestamp()
for i,(case,(N,k,t,v,source)) in enumerate(sorted(best.items(),key=lambda x:(x[1][0],x[1][1],x[0]))):
    seconds=min(100,max(0,stop-time.time()-10))
    if seconds<5:break
    dest=ROOT/'staging'/f'{case}__prune_N{N}_p{__import__("os").getpid()}.txt'
    cmd=[str(ROOT/'bin/prune_redundant'),str(t),str(k),str(v),str(seconds),source,str(dest),'2']
    log=ROOT/'logs'/f'prune_{case}.log'
    print('PRUNE_START',i,case,N,flush=True)
    with log.open('w') as f:
        try:r=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,timeout=seconds+15)
        except subprocess.TimeoutExpired:print('PRUNE_TIMEOUT',case,flush=True);continue
    tail=log.read_text().splitlines()[-3:]
    print('PRUNE_END',case,r.returncode,tail,flush=True)
    if dest.exists():
        receipt={'case':case,'source':source,'output':str(dest),'source_N':N,'returncode':r.returncode,'at_utc':dt.datetime.now(dt.timezone.utc).isoformat()}
        dest.with_suffix('.prune.json').write_text(json.dumps(receipt,indent=2))
print('PRUNE_CAMPAIGN_COMPLETE',flush=True)
