# The run's focused_blocks.py, unchanged except for this header and the working directory P (the run used its own
# work folder). It is shipped for reference: it reads the run's intermediate files tree.json (a listing of the
# ca-tools repository), all_full_cliques.json, drop_overlap_blocks.json and wide_blocks.json and downloads the
# table files it needs; of its output only the rows of CA_136_2_15_10.txt (v = 10) are used here (rows.tsv).
from __future__ import annotations
from pathlib import Path
import concurrent.futures,heapq,json,random,re,time,urllib.request
P=Path('.');T=json.load(open(P.parent/'tree.json'));C=json.load(open(P/'all_full_cliques.json'));DB=json.load(open(P/'drop_overlap_blocks.json'));WB=json.load(open(P/'wide_blocks.json'));A={v:[] for v in [10,12,23]}
for it in T['tree']:
 m=re.search(r'CA_(\d+)_(\d+)_(\d+)_(\d+)(?:_[^/]*)?\.txt$',it['path'])
 if not m:continue
 n,t,k,v=map(int,m.groups())
 if t==2 and v in A and k<=2000:A[v].append({'N':n,'k':k,'sha':it['sha'],'file':it['path'],'v':v})
roots=[]
for v,arr in A.items():
 bestk={}
 for z in arr:bestk[z['k']]=min(z['N'],bestk.get(z['k'],z['N']))
 kept={}
 for z in arr:
  mn=min(nn for kk,nn in bestk.items() if kk>=z['k'])
  if z['N']>mn+v-2:continue
  old=kept.get(z['sha'])
  if old is None or z['file'].startswith('table/arrays/'):kept[z['sha']]=z
 roots.extend(kept.values())
(P/'wide_starts').mkdir(exist_ok=True)
def fetch(z):
 f=z['file'];path=P/'wide_starts'/f.replace('/','--')
 if not path.exists():path.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/chrispbsmolen/ca-tools/main/'+f).read())
 a=[]
 for l in path.read_text().splitlines():
  if not l.strip() or l.startswith('#'):continue
  tok=l.split();a.append(list(map(int,tok)) if len(tok)>1 else list(map(int,tok[0])))
 return z,a
OUT={}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 futures=[pool.submit(fetch,z) for z in roots]
 for fut in futures:
  z,a=fut.result();f=z['file'];n=len(a);k=len(a[0]);v=z['v'];rng=random.Random(191+k*13+n);full=(1<<k)-1
  pl=[]
  for row in a:
   planes=[0]*((v-1).bit_length())
   for c,x in enumerate(row):
    for b in range(len(planes)):
     if x>>b&1:planes[b]|=1<<c
   pl.append(planes)
  def diff(i,j):
   m=0
   for x,y in zip(pl[i],pl[j]):m|=x^y
   return m
  known=C.get(f,{}).get('clique',[0]); prior={}
  for prev in [DB.get(f,{}),WB.get(f,{})]:
   for d,b in prev.get('blocks',{}).items():
    d=int(d)
    if d not in prior or b['k']>prior[d]['k']:prior[d]=b
  previous_rows=[x for b in prior.values() for x in b['rows']];rowpool=sorted(set(list(range(min(64,n)))+rng.sample(range(n),min(n,160))+known+previous_rows));q=len(rowpool);idx={r:i for i,r in enumerate(rowpool)};dm=[[0]*q for _ in range(q)]
  top=[]
  for i in range(q):
   for j in range(i):
    mask=diff(rowpool[i],rowpool[j]);dm[i][j]=dm[j][i]=mask;it=(bin(mask).count('1'),i,j,mask)
    if len(top)<6:heapq.heappush(top,it)
    elif it>top[0]:heapq.heapreplace(top,it)
  blocks={d:dict(b) for d,b in prior.items()};blocks[1]={'k':k,'rows':[0],'cols':list(range(k))}
  for d in range(2,len(known)+1):
   if d not in blocks or k>blocks[d]['k']:blocks[d]={'k':k,'rows':known[:d],'cols':list(range(k))}
  def record(chosen,mask):
   d=len(chosen);sc=bin(mask).count('1')
   if d not in blocks or sc>blocks[d]['k']:blocks[d]={'k':sc,'rows':[rowpool[i] for i in chosen],'cols':[c for c in range(k) if mask>>c&1]}
  seeds=[([i,j],m) for _,i,j,m in top]
  if len(known)>=2:seeds.append(([idx[r] for r in known[:2]],full))
  for _ in range(12):
   i,j=rng.sample(range(q),2);seeds.append(([i,j],dm[i][j]))
  for chosen,mask in seeds:
   while True:
    record(chosen,mask)
    if len(chosen)>=v:break
    winner=-1;winning=-1;winmask=0
    for ri in range(q):
     if ri in chosen:continue
     m=mask
     for ci in chosen:m&=dm[ri][ci]
     sc=bin(m).count('1')
     if sc>winning or sc==winning and rng.random()<0.07:winning=sc;winner=ri;winmask=m
    if winning<2:break
    chosen=chosen+[winner];mask=winmask
  # Coordinate descent at each retained block size; rebuild absent-row intersection.
  for d in sorted(blocks):
   if d<2:continue
   chosen=[idx[x] for x in blocks[d]['rows']];mask=sum(1<<c for c in blocks[d]['cols']);score=blocks[d]['k']
   for sweep in range(5):
    changed=False
    for pos in rng.sample(range(d),d):
     others=chosen[:pos]+chosen[pos+1:];base=full
     for ii,i in enumerate(others):
      for j in others[:ii]:base&=dm[i][j]
     winner=chosen[pos];wmask=mask;winning=score
     for ri in range(q):
      if ri in others:continue
      m=base
      for ci in others:m&=dm[ri][ci]
      sc=bin(m).count('1')
      if sc>winning:winning=sc;winner=ri;wmask=m
     if winner!=chosen[pos]:chosen[pos]=winner;mask=wmask;score=winning;changed=True
    if not changed:break
   record(chosen,mask)
  OUT[f]={'N':n,'v':v,'fullk':k,'blocks':blocks,'sha':z['sha']};print(f,[(d,b['k']) for d,b in blocks.items()],flush=True)
(P/'focused_blocks.json').write_text(json.dumps(OUT,indent=2));print('FINISHED',len(OUT))
