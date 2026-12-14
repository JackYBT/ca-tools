#!/usr/bin/env python3
"""Bounded independent searches; every output is still checked by an exact checker."""
from __future__ import annotations
import concurrent.futures as cf
import datetime as dt
import json
import os
from pathlib import Path
import subprocess
import threading
import time
from zoneinfo import ZoneInfo
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
END=dt.datetime(2026,12,13,4,15,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
ENV={**os.environ,'OMP_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
LOCK=threading.Lock()

def event(**data:object)->None:
 data={'time_pt':dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),**data}
 with LOCK:
  with open('logs/search-events.jsonl','a') as f:f.write(json.dumps(data)+'\n')
  print(json.dumps(data),flush=True)

def run(task:tuple[int,int,int,int,int,int])->None:
 t,q,n,start,maximum,share=task
 state=None
 for k in range(start,maximum+1):
  if time.time()>END:return
  tag=f't{t}_k{k}_v{q}__shared{share}_n{n}'
  dest=Path('staging')/(tag+'.txt')
  head=''
  if share==3:
   # Affine-plane points: every line contains <=q columns, hence no t
   # collinear points for q<t. Distinct points give necessary head rank3.
   if q>=t:raise ValueError('Need an independently constructed head set')
   hp=Path('inputs')/f'heads_t{t}_q{q}_s3_k{k}.txt'
   hp.write_text(''.join(f'1 {c%q} {c//q}\n' for c in range(k)))
   head=str(hp)
  seconds=150 if k==start else 180
  cmd=['bin/shared',str(t),str(q),str(n),str(k),str(share),str(seconds),'2',str(dest),str(2026121300+t*100000+q*1000+n*10+k),head,str(state) if state else '-']
  event(action='START',kind='shared',case=tag,cmd=cmd)
  with open('logs/'+tag+'.log','w') as log:
   try:r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=min(seconds+20,END-time.time()+1),env=ENV)
   except subprocess.TimeoutExpired:event(action='TIMEOUT',case=tag);return
  event(action='END',case=tag,returncode=r.returncode)
  if r.returncode!=0:return
  state=Path(str(dest)+'.state')

def main()->None:
 tasks=[(5,7,3,25,29,2),(4,17,2,36,40,2),(5,8,3,24,30,2),(6,5,4,22,25,3),
        (4,19,2,40,44,2),(5,9,3,25,31,2),(4,23,2,48,52,2),(6,5,3,16,18,3),
        (6,5,2,13,15,3),(4,16,2,35,39,2),
        (6,3,4,16,18,2),(5,8,4,35,38,2),(6,7,2,17,19,2)]
 with cf.ThreadPoolExecutor(max_workers=4) as pool:
  list(pool.map(run,tasks))
 event(action='INITIAL_COMPLETE')
if __name__=='__main__':main()
