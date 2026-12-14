#!/usr/bin/env python3
import concurrent.futures as cf
import json
import os
from pathlib import Path
import subprocess
import time
os.chdir(Path(__file__).resolve().parent.parent)
records=json.load(open('kit/records.json'))['tables']
base=[]
for l in open('kit/BASELINE.tsv'):
 if l.startswith('#') or not l.strip():continue
 base.append(tuple(map(int,l.split()[:4])))
def bound(t,k,v):return next((x['N'] for x in records.get(f't{t}_v{v}',{}).get('rows',[]) if x['k']>=k),0)
def own(t,k,v):return min([N for T,K,V,N in base if T==t and V==v and K>=k] or [10**12])
tasks=[]
for s in (2,3):
 for t,q,n in [(4,4,2),(4,5,2),(4,7,2),(4,8,2),(4,9,2),(5,4,2),(5,4,3),(5,4,4),(5,5,2),(5,5,3),(5,7,2),(6,3,2),(6,3,3),(6,4,2),(6,4,3),(6,4,4),(6,4,5),(6,5,2),(6,5,3)]:
  if t<5:continue
  N=n*(q**t-q**s)+q**s
  head=f'heads/t{t}_q{q}_s3.txt'
  if s==3:
   # Head search runs separately, wait briefly for the required file.
   for _ in range(40):
    if Path(head).exists():break
    time.sleep(1)
   if not Path(head).exists():continue
   maxk=sum(1 for _ in open(head))
  else:maxk=(q+1)*(t-1)
  mk=next((k for k in range(t+1,maxk+1) if N<min(bound(t,k,q),own(t,k,q))),None)
  if mk is None:continue
  # Start at the first record, then one more column and the largest head set.
  for k in sorted(set([mk,min(mk+1,maxk),maxk])):
   name=f'shared_s{s}_t{t}_q{q}_n{n}_k{k}'
   cmd=['bin/shared',str(t),str(q),str(n),str(k),str(s),'70','2',f'staging/t{t}_k{k}_v{q}__s{s}_N{N}.txt',str(92000+len(tasks))]
   if s==3:cmd.append(head)
   tasks.append((name,cmd))
tasks=[task for task in tasks if not Path(task[1][8]).exists()]
while 'PROJECTIVE COMPLETE' not in Path('logs/projective.log').read_text():time.sleep(3)
print('TASKS',len(tasks),flush=True)
def run(task):
 name,cmd=task
 with open(f'logs/{name}.log','w') as f:
  try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=85);print(name,'EXIT',r.returncode,flush=True)
  except subprocess.TimeoutExpired:print(name,'TIMEOUT',flush=True)
with cf.ThreadPoolExecutor(max_workers=1) as ex:list(ex.map(run,tasks))
print('SHARED COMPLETE',flush=True)
