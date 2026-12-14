#!/usr/bin/env python3
"""Walk through valid whole-column replacements, then retry the next column."""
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
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
LOCK=threading.Lock()
END=dt.datetime(2026,12,13,4,10,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
def event(**kw:object)->None:
 with LOCK:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def best(t:int,q:int,n:int,g:str)->tuple[int,Path]|None:
 choices=[]
 for folder in ['inputs/prior_graph','staging']:
  for p in Path(folder).glob('*.state'):
   h=p.open().readline().split()
   if len(h)==9 and h[0]=='GRAPH_OVERLAP_V1' and tuple(map(int,h[1:4]))==(t,q,n) and h[7]==g and int(h[8])==0:choices.append((int(h[4]),p))
 return max(choices,key=lambda x:(x[0],x[1].stat().st_mtime_ns)) if choices else None

def execute(cmd:list[str],log:Path,budget:float)->int:
 with log.open('w') as stream:
  try:r=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=budget+15,env={**os.environ,'OMP_NUM_THREADS':'1'})
  except subprocess.TimeoutExpired:return 124
 return r.returncode

def task(spec:tuple[int,int,int,str,int])->None:
 t,q,n,g,maximum=spec
 found=best(t,q,n,g)
 if found is None:return
 k,warm=found;seed=2040000+t*10000+q*100+n*10
 rng=random.Random(seed)
 local_end=min(END,time.time()+900)
 if t>=5:local_end=min(local_end,time.time()+450)
 cap=0 if t==4 and q<=5 else 48
 iteration=0;success=0
 while time.time()<local_end and k<maximum:
  iteration+=1
  out=Path('staging')/f't{t}_k{k+1}_v{q}__walk_{g}_n{n}_s{seed+iteration}.txt'
  budget=min(50,local_end-time.time())
  if budget<2:break
  cmd=['bin/complete_column_v2',str(t),str(q),str(n),str(k+1),g,str(budget),str(out),str(warm),str(seed+iteration),str(cap)]
  rc=execute(cmd,Path('logs')/(out.stem+'.log'),budget)
  if rc==0:
   k+=1;warm=Path(str(out)+'.state');success+=1
   event(action='EXTENDED',t=t,q=q,n=n,g=g,k=k,source=str(warm));continue
  # Re-complete a column while forbidding its old values, retaining validity.
  c=rng.randrange(k)
  mutation=Path('staging')/f'walkstate_t{t}_q{q}_n{n}_{g}_k{k}_i{iteration}_s{seed}.candidate'
  budget=min(20,local_end-time.time())
  if budget<2:break
  cmd=['bin/complete_column_v2',str(t),str(q),str(n),str(k),g,str(budget),str(mutation),str(warm),str(seed+100000+iteration),str(cap),str(c),'1']
  rc=execute(cmd,Path('logs')/(mutation.stem+'.log'),budget)
  if rc==0:warm=Path(str(mutation)+'.state')
  if iteration%20==0:event(action='WALK_PROGRESS',t=t,q=q,n=n,g=g,k=k,iteration=iteration,extensions=success)
 event(action='WALK_DONE',t=t,q=q,n=n,g=g,k=k,iteration=iteration,extensions=success)
if __name__=='__main__':
 while 'COLUMN_COMPLETE' not in Path('logs/column-search.log').read_text():time.sleep(2)
 specs=[(4,4,5,'matching',56),(4,5,5,'matching',80),(4,11,3,'matching',70),(4,13,3,'matching',85),
        (4,9,4,'matching',100),(4,5,6,'matching',115),(4,9,3,'matching',50),(4,4,4,'matching',38),
        (5,4,4,'matching',25),(5,4,3,'path',18),(6,4,5,'matching',26),(6,4,4,'matching',21),
        (4,11,4,'matching',110),(4,4,3,'path',22),(4,5,3,'path',28),(5,5,2,'path',15)]
 with cf.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(task,specs))
 event(action='WALK_COMPLETE')
