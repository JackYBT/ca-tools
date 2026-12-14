import concurrent.futures as cf
from pathlib import Path
import subprocess
import os
os.chdir(Path(__file__).resolve().parent.parent)
params=[(4,4,5,4,2,18),(4,4,5,5,3,22),(4,5,13,2,2,21),(4,7,25,1,2,20),(4,8,13,2,2,22),(4,9,5,5,2,24),(4,4,5,8,4,36),(4,4,17,4,5,57),(4,5,13,3,3,33),(4,5,13,4,4,46),(4,7,16,4,3,51),(4,7,16,5,4,77),(4,8,39,2,3,74),(4,9,10,5,3,50),(5,4,11,2,2,13),(5,4,11,2,3,17),(5,4,11,3,4,23),(6,4,7,2,2,13),(6,4,7,3,3,16),(6,4,7,3,4,19),(6,4,13,2,5,22),(4,11,61,1,2,27),(4,13,17,2,2,30)]
def run(z):
 i,par=z;t,q,d,B,n,mk=par
 name=f'pg_t{t}_q{q}_d{d}_b{B}_n{n}'
 with open(f'logs/{name}.log','w') as f:
  cmd=['bin/projective',str(t),str(q),str(d),str(B),str(n),'70',str(mk),'2','staging',str(96000+i)]
  try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=150);print(name,'EXIT',r.returncode,flush=True)
  except subprocess.TimeoutExpired:print(name,'TIMEOUT',flush=True)
with cf.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(run,enumerate(params)))
print('PROJECTIVE COMPLETE',flush=True)
