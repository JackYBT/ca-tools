#!/usr/bin/env python3
from __future__ import annotations
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time
from zoneinfo import ZoneInfo
ROOT=Path(__file__).resolve().parent.parent
os.chdir(ROOT)
END=dt.datetime(2026,12,13,3,25,tzinfo=ZoneInfo('America/Los_Angeles')).timestamp()
SEEN=set()
def event(**kw:object)->None:print(dt.datetime.now(ZoneInfo('America/Los_Angeles')).isoformat(),json.dumps(kw),flush=True)
def proved(case:str)->bool:
 for p in Path('receipts').glob('v2_'+case+'__*.check.json'):
  try:r=json.loads(p.read_text())
  except (OSError,ValueError):continue
  if r.get('status')=='VALID' and r.get('returncode')==0:return True
 return False
def key(p:Path)->tuple[int,int,int]:
 t,k,v=map(int,re.match(r't(\d+)_k(\d+)_v(\d+)',p.name).groups())
 return (0 if t==6 else 1 if t==5 else 2,k,v)
if __name__=='__main__':
 for i,p in enumerate(sorted(Path('inputs/patch_parents').glob('*.txt'),key=key)):
  if time.time()>END:break
  m=re.match(r'(t(\d+)_k(\d+)_v(\d+))',p.name);case=m[1];t,k,q=map(int,m.groups()[1:])
  if proved(case):continue
  raw=p.read_bytes();sha=hashlib.sha256(raw).hexdigest()[:16]
  out=Path('staging')/(case+f'__patch_prune_src{sha}.txt');log=Path('logs')/(out.stem+'.log')
  budget=min(40,max(0,END-time.time()))
  if budget<2:break
  cmd=['bin/prune_patch',str(t),str(k),str(q),str(p),str(out),str(budget),str(8000000+i*137)]
  with log.open('w') as stream:
   try:r=subprocess.run(cmd,stdout=stream,stderr=subprocess.STDOUT,timeout=budget+12,env={**os.environ,'OMP_NUM_THREADS':'1'})
   except subprocess.TimeoutExpired:event(action='TIMEOUT',case=case);continue
  tail=log.read_text().splitlines()[-2:]
  event(action='PATCH_PRUNE_END',case=case,rc=r.returncode,tail=tail)
 event(action='PATCH_PRUNE_COMPLETE')
