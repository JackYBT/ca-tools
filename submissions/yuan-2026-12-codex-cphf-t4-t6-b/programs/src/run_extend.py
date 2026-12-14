from pathlib import Path
import os
import re
import subprocess
os.chdir(Path(__file__).resolve().parent.parent)
files=sorted(Path('states').glob('*.state'),key=lambda p:int(re.search(r'_k(\d+)',p.name)[1]))
for wave in range(3):
 for i,p in enumerate(files):
  t,k,q,n=map(int,re.match(r't(\d+)_k(\d+)_v(\d+)_n(\d+)',p.name).groups())
  name=f'ext_t{t}_q{q}_n{n}_from{k}_w{wave}'
  with open(f'logs/{name}.log','w') as f:
   cmd=['bin/extend',str(t),str(q),str(n),str(k+1),str(k+4),'100','2','staging',str(102000+wave*100+i),str(p)]
   try:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=135);print(name,'EXIT',r.returncode,flush=True)
   except subprocess.TimeoutExpired:print(name,'TIMEOUT',flush=True)
print('EXTENSION COMPLETE',flush=True)
