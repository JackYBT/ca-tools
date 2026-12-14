#!/usr/bin/env python3
"""Find genuine row cuts on prior reduced-alphabet objects and fresh fusions."""
from __future__ import annotations
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time
from zoneinfo import ZoneInfo
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
END=dt.datetime(2026,12,13,4,5,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
INF=10**20
TABLE=json.loads(Path('kit/records.json').read_text())['tables']
BASE=[]
for line in Path('kit/BASELINE.tsv').read_text().splitlines():
 if line.strip() and not line.startswith('#'):BASE.append(tuple(map(int,line.split()[:4])))
def bound(t:int,k:int,v:int)->int:
 public=next((int(r['N']) for r in TABLE.get(f't{t}_v{v}',{}).get('rows',[]) if int(r['k'])>=k),0)
 own=min((N for T,K,V,N in BASE if (T,V)==(t,v) and K>=k),default=INF)
 return min(public,own)
def event(**kw:object)->None:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
SEEN=set()
def probe(p:Path)->None:
 match=re.match(r't(\d+)_k(\d+)_v(\d+)',p.name)
 if not match or '__constant_' in p.name:return
 t,k,v=map(int,match.groups())
 if t<4 or v not in [6,10,12,14,15]:return
 stamp=(str(p),p.stat().st_mtime_ns,p.stat().st_size)
 if stamp in SEEN:return
 SEEN.add(stamp)
 raw=p.read_bytes();N=sum(bool(l.strip()) and not l.strip().startswith(b'#') for l in raw.splitlines())
 if N-1>=bound(t,k,v):return
 sha=hashlib.sha256(raw).hexdigest()
 out=Path('staging')/f't{t}_k{k}_v{v}__constant_prune_src{sha[:16]}.txt'
 if out.exists():return
 log=Path('logs')/(out.stem+'.log')
 cmd=['bin/prune_constants',str(t),str(k),str(v),str(p),str(out),str(v)]
 with log.open('w') as stream:
  try:r=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=min(180,max(1,END-time.time())),env={**os.environ,'OMP_NUM_THREADS':'1'})
  except subprocess.TimeoutExpired:event(action='TIMEOUT',parent=p.name);return
 if r.returncode!=0:return
 new=out.read_bytes();newN=sum(bool(l.strip()) and not l.strip().startswith(b'#') for l in new.splitlines())
 event(action='ROW_CUT_REQUIRES_CHECK',case=match[0],oldN=N,N=newN,parent=str(p),candidate=str(out))
 Path('receipts').joinpath(out.stem+'.derivation.json').write_text(json.dumps({'parent':str(p),'parent_sha256':sha,'parent_N':N,'N':newN,'method':'Exact constant-row redundancy test followed by a required full exact check','stdout':log.read_text()},indent=2))
 # Include every cheap eligible prefix of the large prior v6 object, avoiding
 # repeated closure work on alphabets that cannot improve either bound.
 if k>=100 and v==6:
  rows=[]
  for line in new.splitlines():
   if line and not line.startswith(b'#'):
    a=line.split();rows.append(bytes(map(int,a)) if len(a)>1 else bytes(int(c) for c in line.decode()))
  for width in range(t+1,k):
   if newN>=bound(t,width,v):continue
   restricted=list(dict.fromkeys(row[:width] for row in rows))
   dest=Path('staging')/f't{t}_k{width}_v{v}__constant_prefix_src{sha[:16]}.txt'
   if not dest.exists():dest.write_bytes(b''.join(b' '.join(str(x).encode() for x in row)+b'\n' for row in restricted))
if __name__=='__main__':
 for p in sorted(Path('inputs/redundancy_parents').glob('*.txt')):
  if time.time()>=END:break
  probe(p)
 event(action='PRIOR_REDUNDANCY_COMPLETE')
 while time.time()<END:
  for p in Path('staging').glob('t*_v*.txt'):
   if time.time()>=END:break
   if time.time()-p.stat().st_mtime>=3:probe(p)
  time.sleep(10)
