import concurrent.futures as cf
import json
import os
from pathlib import Path
import subprocess
os.chdir(Path(__file__).resolve().parent.parent)
recs=json.load(open('kit/records.json'))['tables'];base=[]
for l in open('kit/BASELINE.tsv'):
 if l.startswith('#') or not l.strip():continue
 base.append(tuple(map(int,l.split()[:4])))
def bound(t,k,v):return min(next((r['N'] for r in recs[f't{t}_v{v}']['rows'] if r['k']>=k),0),min([N for T,K,V,N in base if T==t and V==v and K>=k] or [10**12]))
params=[(4,4,3,'path'),(4,5,3,'path'),(4,4,4,'matching'),(4,7,3,'path'),(4,8,3,'matching'),(4,9,3,'path'),(5,4,2,'path'),(5,4,3,'path'),(5,4,4,'matching'),(6,4,2,'path'),(6,4,4,'matching'),(6,4,5,'matching'),(4,5,4,'matching'),(4,7,3,'matching'),(4,8,3,'path'),(4,9,3,'matching'),(4,4,5,'matching'),(4,4,6,'matching'),(5,4,5,'matching'),(5,4,6,'matching'),(5,5,2,'path'),(5,5,3,'path'),(6,3,3,'path'),(6,3,4,'matching'),(6,4,3,'path'),(6,5,2,'path'),(4,5,3,'matching'),(4,5,5,'matching'),(4,7,4,'matching'),(4,8,4,'matching'),(4,9,4,'matching'),(4,11,3,'matching'),(4,13,3,'matching')]
def run(item):
 idx,(t,q,n,g)=item;E=n-1 if g=='path' else n//2;N=n*(q**t-q)+q-E*(q*q-q)
 mk=next((k for k in range(t+1,110) if N<bound(t,k,q)),None)
 if mk is None:return
 old=None;scalar=Path(f'staging/t{t}_k{mk}_v{q}__graph_{g}_n{n}.txt.state')
 start=mk if scalar.exists() else max(t,mk-2)
 if scalar.exists():old=str(scalar)
 for k in range(start,mk+7):
  name=f'blocks_t{t}_q{q}_n{n}_{g}_k{k}';dest=f'staging/t{t}_k{k}_v{q}__graph_blocks_{g}_n{n}.txt'
  cmd=['bin/graph_blocks',str(t),str(q),str(n),str(k),g,'120','2',dest,str(140000+idx*100+k)]
  if old:cmd.append(old)
  with open(f'logs/{name}.log','w') as f:
   try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=145)
   except subprocess.TimeoutExpired:print(name,'TIMEOUT',flush=True);break
  print(name,'EXIT',r.returncode,flush=True)
  if r.returncode:break
  old=dest+'.state'
with cf.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(run,enumerate(params)))
print('BLOCK GRAPH COMPLETE',flush=True)
