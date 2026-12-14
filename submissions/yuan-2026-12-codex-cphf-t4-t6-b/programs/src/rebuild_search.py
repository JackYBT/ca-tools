#!/usr/bin/env python3
"""Delete a few columns from a valid family, then rebuild jointly to escape rigidity."""
from __future__ import annotations
import concurrent.futures as cf
import datetime as dt
import json
import os
from pathlib import Path
import random
import threading
import time
from zoneinfo import ZoneInfo
from walk_search import best,execute
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
LOCK=threading.Lock()
END=dt.datetime(2026,12,13,4,8,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
def event(**kw:object)->None:
 with LOCK:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def restriction(path:Path,columns:list[int],out:Path)->None:
 words=path.read_text().split();t,q,n,k,V,E=map(int,words[1:7]);g=words[7]
 start=9+n*(t-1);z=[list(map(int,words[start+r*k:start+(r+1)*k])) for r in range(V)]
 raw='GRAPH_OVERLAP_V1 '+' '.join(map(str,[t,q,n,len(columns),V,E]))+f' {g} 0\n'
 raw+=' '.join(words[9:start])+'\n'
 raw+=''.join(' '.join(str(row[c]) for c in columns)+'\n' for row in z)
 out.write_text(raw)
def task(spec:tuple[int,int,int,str,int])->None:
 t,q,n,g,maximum=spec
 current=best(t,q,n,g)
 if current is None:return
 k,base=current;seed=4100000+t*10000+q*100+n*10
 rng=random.Random(seed)
 stop=min(END,time.time()+900);attempt=0;extensions=0
 cap=0 if t==4 and q<=5 else 48
 while time.time()<stop and k<maximum:
  newer=best(t,q,n,g)
  if newer is not None and newer[0]>k:k,base=newer
  attempt+=1;drop=2+attempt%4
  keep=sorted(rng.sample(range(k),k-drop))
  state=Path('staging')/f'rebuildstate_t{t}_q{q}_n{n}_{g}_k{k-drop}_a{attempt}_s{seed}.state'
  restriction(base,keep,state)
  success=True
  for target in range(k-drop+1,k+2):
   remaining=stop-time.time()
   if remaining<2:success=False;break
   budget=min(35,remaining)
   if target==k+1:out=Path('staging')/f't{t}_k{target}_v{q}__rebuild_{g}_n{n}_a{attempt}_s{seed}.txt'
   else:out=Path('staging')/f'rebuildwork_t{t}_q{q}_n{n}_k{target}_a{attempt}_s{seed}.candidate'
   cmd=['bin/complete_column_v3',str(t),str(q),str(n),str(target),g,str(budget),str(out),str(state),str(seed+attempt*137+target),str(cap),'-1',str(int(target<=k))]
   rc=execute(cmd,Path('logs')/(out.stem+'.log'),budget)
   if rc:success=False;break
   state=Path(str(out)+'.state')
  if success:
   k+=1;base=state;extensions+=1
   event(action='EXTENDED',t=t,q=q,n=n,g=g,k=k,attempt=attempt,source=str(base))
  if attempt%20==0:event(action='PROGRESS',t=t,q=q,n=n,g=g,k=k,attempt=attempt,extensions=extensions)
 event(action='DONE',t=t,q=q,n=n,g=g,k=k,attempts=attempt,extensions=extensions)
if __name__=='__main__':
 specs=[(4,5,5,'matching',78),(4,4,5,'matching',56),(4,9,4,'matching',98),(4,13,3,'matching',85),
        (4,11,3,'matching',67),(4,5,6,'matching',115),(4,9,3,'matching',50),(5,4,3,'path',18),
        (4,4,4,'matching',37),(6,4,5,'matching',26),(5,4,4,'matching',25),(4,11,4,'matching',115)]
 with cf.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(task,specs))
 event(action='REBUILD_COMPLETE')
