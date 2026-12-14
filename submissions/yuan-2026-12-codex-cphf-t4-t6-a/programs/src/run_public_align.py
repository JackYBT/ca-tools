import json
import os
from pathlib import Path
import subprocess
os.chdir(Path(__file__).resolve().parent.parent)
meta=json.load(open('inputs/public_families.json'))
meta.sort(key=lambda m:(m['t']!=6 or m['q']!=3,m['t']!=5 or m['k']!=22,m['k']))
for m in meta:
 p=Path('inputs')/Path(m['local']).name
 name=f'public_tree_t{m["t"]}_q{m["q"]}_k{m["k"]}'
 with open('logs/'+name+'.log','w') as f:
  cmd=['python3','src/align_tree.py',str(p),'--t',str(m['t']),'--q',str(m['q']),'--masks-per-edge','6','--out-dir','staging']
  if m['k']<40:cmd+=['--verify-rank']
  try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=180,env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'});print(name,'EXIT',r.returncode,flush=True)
  except subprocess.TimeoutExpired:print(name,'TIMEOUT',flush=True)
 if m['t']==6 and m['q']==3:
  with open('logs/public_align2_t6_q3_k13.log','w') as f:
   cmd=['python3','src/align2.py',str(p.with_suffix('.json')),'--seconds','100','--verify-rank','--out-dir','staging']
   try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=130,env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'});print('PUBLIC_ALIGN2_Q3',r.returncode,flush=True)
   except subprocess.TimeoutExpired:print('PUBLIC_ALIGN2_Q3 TIMEOUT',flush=True)
print('PUBLIC ALIGN COMPLETE',flush=True)
