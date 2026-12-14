#!/usr/bin/env python3
"""Extend the prior cyclic engine on untouched regions; no previous arrays copied."""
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
END=dt.datetime(2026,12,13,4,10,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
LOCK=threading.Lock()
def event(**kw:object)->None:
 with LOCK:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def task(index_spec:tuple[int,tuple[object,...]])->None:
 i,spec=index_spec
 kind,t,q,d,B,n,secs,minK,ext,miss,maxN,fuse=spec
 if time.time()>END:return
 tag=f'fps_{kind}_t{t}_q{q}_d{d}_B{B}_n{n}_v{fuse or q}'
 cmd=['bin/fps',str(kind),str(t),str(q),str(d),str(B),str(n),str(secs),str(minK),str(ext),str(miss),str(maxN),'2','staging',str(8013000+i*103),str(fuse)]
 event(action='START',name=tag,cmd=cmd)
 with open('logs/'+tag+'.log','w') as log:
  try:r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=min(1200,max(1,END-time.time())),env={**os.environ,'OMP_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'1'})
  except subprocess.TimeoutExpired:event(action='TIMEOUT',name=tag);return
 event(action='END',name=tag,rc=r.returncode)
if __name__=='__main__':
 while 'SMALL_COMPLETE' not in Path('logs/small-search.log').read_text():time.sleep(5)
 specs=[('aff',4,16,7,6,2,60,36,12,250,196335,0),('aff',4,11,7,6,2,75,29,16,300,42580,0),
        ('proj',4,13,17,3,2,75,35,14,250,83472,0),('aff',5,7,5,4,2,45,17,16,300,46799,6),
        ('proj',4,17,29,2,2,75,37,12,200,245632,0),('aff',4,19,27,2,2,75,41,12,200,384084,0),
        ('aff',4,23,7,8,2,75,49,10,200,827332,0),('proj',4,4,17,7,7,240,111,18,500,2019,0),
        ('proj',4,4,17,8,8,180,130,20,500,2271,0),('proj',4,5,13,10,6,180,125,18,500,4374,0),
        ('aff',5,7,5,6,3,90,26,16,250,62418,0),('aff',5,7,5,8,4,90,37,14,200,79218,0),
        ('proj',6,7,43,1,2,90,17,10,150,453772,6),('aff',6,5,11,3,5,75,27,14,200,93724,0),
        ('aff',6,3,11,3,7,90,28,18,300,5808,0),('aff',6,4,11,3,6,90,27,18,250,28931,0),
        ('aff',4,25,7,8,2,90,53,8,150,1156224,0),('aff',4,11,7,6,2,90,29,18,400,43789,10),
        ('proj',4,13,17,3,2,90,35,18,350,85498,12),('aff',4,16,7,6,2,90,36,16,250,192493,14),
        ('aff',4,16,7,6,2,90,36,16,250,192494,15)]
 with cf.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(task,enumerate(specs)))
 event(action='CYCLIC_COMPLETE')
