#!/usr/bin/env python3
"""Unrestricted affine extensions, warm-started by newly built homogeneous CPHFs."""
from __future__ import annotations
import concurrent.futures as cf
import datetime as dt
import json
import os
from pathlib import Path
import random
import subprocess
import threading
import time
from zoneinfo import ZoneInfo
from pg_select import Field
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
END=dt.datetime(2026,12,13,4,10,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
LOCK=threading.Lock()
def event(**kw:object)->None:
 with LOCK:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def convert(path:Path)->Path|None:
 vals=list(map(int,path.read_text().split()));t,q,n,k,s=vals[:5];p=5
 head=[vals[p+c*s:p+(c+1)*s] for c in range(k)];p+=k*s
 tails=[vals[p+r*k:p+(r+1)*k] for r in range(n)]
 f=Field(q);rng=random.Random(99131+t+q+n+k)
 answer=[];witness=[]
 for r in range(n):
  points=[head[c]+f.digits(tails[r][c],q,t-s) for c in range(k)]
  w=None
  for _ in range(20000):
   trial=[rng.randrange(q) for _ in range(t)]
   if all(f.dot(trial,v) for v in points):w=trial;break
  if w is None:return None
  basis=[w]
  for j in range(t):
   u=[int(d==j) for d in range(t)]
   if f.rank(basis+[u])>len(basis):basis.append(u)
  assert len(basis)==t
  encoded=[]
  for v in points:
   scale=f.inv[f.dot(w,v)]
   encoded.append(f.encode([f.mul[scale][f.dot(b,v)] for b in basis[1:]],q))
  answer.append(encoded);witness.append(basis)
 dest=Path('inputs')/(path.stem+'.affine.state')
 dest.write_text(str(k)+'\n'+''.join(' '.join(map(str,row))+'\n' for row in answer))
 dest.with_suffix('.json').write_text(json.dumps({'source':str(path),'t':t,'q':q,'n':n,'k':k,'basis':witness},indent=2))
 event(action='CONVERTED',source=str(path),destination=str(dest),k=k)
 return dest

def task(spec:tuple[int,int,int,int,int])->None:
 t,q,n,lo,hi=spec
 state=None
 raw=[]
 for p in Path('staging').glob(f't{t}_k*_v{q}__shared*_n{n}.txt.state'):
  vals=p.read_text().split();k=int(vals[3]);matrix=p.with_suffix('')
  if matrix.exists():raw.append((k,p))
 if raw:
  state=convert(max(raw)[1])
 for p in Path('staging').glob(f'state_t{t}_q{q}_n{n}_*.state'):
  if state is None or int(p.read_text().split()[0])>int(state.read_text().split()[0]):state=p
 seed=330000+t*10000+q*100+n
 name=f'wide_t{t}_q{q}_n{n}'
 cmd=['bin/wide',str(t),str(q),str(n),str(lo),str(hi),'100','2','staging',str(seed)]
 if state:cmd.append(str(state))
 event(action='START',name=name,cmd=cmd)
 with open('logs/'+name+'.log','w') as log:
  try:r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=min(1000,max(1,END-time.time())),env={**os.environ,'OMP_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'1'})
  except subprocess.TimeoutExpired:event(action='TIMEOUT',name=name);return
 event(action='END',name=name,rc=r.returncode)
if __name__=='__main__':
 while 'INITIAL_COMPLETE' not in Path('logs/search.log').read_text():time.sleep(5)
 specs=[(5,8,4,37,40),(5,8,3,28,31),(5,3,5,26,29),(6,4,6,27,31),
        (5,7,3,26,30),(5,7,4,37,40),(5,9,3,31,34),(6,3,7,29,33),
        (6,5,5,28,31),(5,5,5,40,45),(5,3,6,31,38),(5,3,7,39,45),
        (6,3,8,34,39),(6,4,7,32,36)]
 with cf.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(task,specs))
 event(action='WIDE_COMPLETE')
