#!/usr/bin/env python3
"""Search with free shared heads; reduce existing shared spaces when useful."""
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
END=dt.datetime(2026,12,13,4,7,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
def event(**kw:object)->None:
 with LOCK:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def header(path:Path)->tuple[int,int,int,int,int]|None:
 try:
  words=path.open().readline().split()
  if len(words)!=5:return None
  t,q,n,k,s=map(int,words)
  if t not in [4,5,6] or not 1<=s<t or n<2 or k<t:return None
  return t,q,n,k,s
 except (OSError,ValueError):return None

def convert(path:Path,desired:int,out:Path)->None:
 w=list(map(int,path.read_text().split()));t,q,n,k,s=w[:5]
 labels=[w[5+c*s:5+(c+1)*s] for c in range(k)];off=5+k*s
 M=[w[off+r*k:off+(r+1)*k] for r in range(n)]
 if desired>s:raise ValueError('Cannot increase a shared dimension by relabeling')
 new=[]
 for r in range(n):
  row=[]
  for c in range(k):
   x=M[r][c];tail=[]
   for _ in range(t-s):tail.append(x%q);x//=q
   digits=labels[c][desired:]+tail
   row.append(sum(v*q**j for j,v in enumerate(digits)))
  new.append(row)
 out.write_text(f'{t} {q} {n} {k} {desired}\n'+''.join(' '.join(map(str,h[:desired]))+'\n' for h in labels)+''.join(' '.join(map(str,row))+'\n' for row in new))

def restrict(path:Path,keep:list[int],out:Path)->None:
 w=list(map(int,path.read_text().split()));t,q,n,k,s=w[:5];off=5+k*s
 labels=[w[5+c*s:5+(c+1)*s] for c in range(k)];M=[w[off+r*k:off+(r+1)*k] for r in range(n)]
 out.write_text(f'{t} {q} {n} {len(keep)} {s}\n'+''.join(' '.join(map(str,labels[c]))+'\n' for c in keep)+''.join(' '.join(str(row[c]) for c in keep)+'\n' for row in M))

def execute(cmd:list[str],log:Path,budget:float)->int:
 with log.open('w') as stream:
  try:r=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=budget+15,env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'})
  except subprocess.TimeoutExpired:return 124
 return r.returncode

def prepare(t:int,q:int,n:int,s:int,seed:int)->Path:
 choices=[]
 for folder in ['inputs/prior_common','inputs/affine_common1','staging']:
  for p in Path(folder).glob('*'):
   if p.suffix not in ['.state','.matrix']:continue
   h=header(p)
   if h is not None and h[:3]==(t,q,n) and h[4]>=s:choices.append((h[3],p,h[4]))
 valid=[]
 for ordinal,(_,p,oldS) in enumerate(sorted(choices,key=lambda x:x[0],reverse=True)[:4]):
  src=Path('staging')/f'jointinput_t{t}_q{q}_n{n}_s{s}_seed{seed}_{ordinal}.state'
  convert(p,s,src)
  out=src.with_suffix('.trim')
  rc=execute(['bin/joint_shared',str(src),'0','30',str(out),str(seed+ordinal),'64','-1','1'],Path('logs')/(out.stem+'.log'),35)
  state=Path(str(out)+'.state')
  if rc==0 and state.exists():valid.append((header(state)[3],state))
 if valid:return max(valid,key=lambda x:x[0])[1]
 # The same t-column basis in each component is a valid starting CPHF.
 p=Path('staging')/f'jointbasis_t{t}_q{q}_n{n}_s{s}_seed{seed}.state'
 heads=[[int(c==j) for j in range(s)] for c in range(t)]
 tail=[q**(c-s) if c>=s else 0 for c in range(t)]
 p.write_text(f'{t} {q} {n} {t} {s}\n'+''.join(' '.join(map(str,h))+'\n' for h in heads)+(' '.join(map(str,tail))+'\n')*n)
 return p

def task(item:tuple[int,tuple[int,int,int,int,int]])->None:
 phase,spec=item;t,q,n,s,maximum=spec
 seed=6040000+t*10000+q*100+n*10+s+phase*1000000
 rng=random.Random(seed)
 start=time.time();stop=min(END,start+(150 if phase==0 else 450))
 warm=prepare(t,q,n,s,seed);k=header(warm)[3]
 event(action='FAMILY_START',t=t,q=q,n=n,s=s,k=k,phase=phase)
 attempt=0;wins=0
 while time.time()<stop and k<maximum and attempt<(100 if phase==0 else 250):
  attempt+=1
  # Try a new column, with a free projective head as well as all private tails.
  out=Path('staging')/f't{t}_k{k+1}_v{q}__joint_shared{s}_n{n}_p{phase}_a{attempt}.txt'
  budget=min(35,max(0,stop-time.time()))
  if budget<2:break
  rc=execute(['bin/joint_shared',str(warm),str(k+1),str(budget),str(out),str(seed+attempt),'64'],Path('logs')/(out.stem+'.log'),budget)
  if rc==0:
   k+=1;warm=Path(str(out)+'.state');wins+=1;event(action='EXTENDED',t=t,q=q,n=n,s=s,k=k,phase=phase);continue
  # Every fifth attempt rebuilds a small block from an exact column restriction.
  if attempt%5==0 and k>=t+3:
   drop=min(k-t,2+attempt%3);keep=sorted(rng.sample(range(k),k-drop))
   shortened=Path('staging')/f'joint_restrict_t{t}_q{q}_n{n}_s{s}_p{phase}_a{attempt}.state'
   restrict(warm,keep,shortened);trial=shortened;complete=True
   for target in range(k-drop+1,k+1):
    budget=min(15,max(0,stop-time.time()))
    if budget<2:complete=False;break
    work=Path('staging')/f'joint_rebuild_t{t}_q{q}_n{n}_s{s}_k{target}_p{phase}_a{attempt}.work'
    rc=execute(['bin/joint_shared',str(trial),str(target),str(budget),str(work),str(seed+attempt*131+target),'64','-1','1'],Path('logs')/(work.stem+'.log'),budget)
    if rc:complete=False;break
    trial=Path(str(work)+'.state')
   if complete:warm=trial
  else:
   budget=min(15,max(0,stop-time.time()))
   if budget<2:break
   mutation=Path('staging')/f'joint_mutate_t{t}_q{q}_n{n}_s{s}_k{k}_p{phase}_a{attempt}.work'
   c=rng.randrange(k)
   rc=execute(['bin/joint_shared',str(warm),str(k),str(budget),str(mutation),str(seed+100000+attempt),'64',str(c),'1'],Path('logs')/(mutation.stem+'.log'),budget)
   if rc==0:warm=Path(str(mutation)+'.state')
 event(action='FAMILY_END',t=t,q=q,n=n,s=s,k=k,phase=phase,attempts=attempt,extensions=wins)
if __name__=='__main__':
 specs=[(4,16,2,1,40),(4,13,2,1,38),(4,11,2,1,34),(6,4,5,2,25),(5,8,3,3,29),
        (5,4,3,2,20),(5,5,2,2,16),(6,3,2,3,14),(6,4,2,4,14),(6,4,4,2,20),
        (5,8,3,2,30),(5,9,3,2,31),(5,7,3,2,29),(6,5,3,3,19),(6,5,2,3,16),
        (6,3,2,4,13),(4,8,3,1,82),(4,9,3,1,56),(4,4,5,1,64),(4,5,6,1,134),
        (4,7,4,1,85),(4,5,5,1,83),(4,4,4,1,40),(4,4,6,1,78),(5,4,2,3,14),
        (6,4,3,3,17),(6,5,2,4,16),(5,9,2,3,22),(5,5,3,2,22),(6,5,3,2,21)]
 for phase in range(2):
  if time.time()>END:break
  with cf.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(task,[(phase,s) for s in specs]))
 event(action='JOINT_COMPLETE')
