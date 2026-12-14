#!/usr/bin/env python3
"""Small MILP for projective-plane head labels with bounded line occupancy."""
import itertools
from pathlib import Path
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

def field(q):
    p,m,poly={4:(2,2,[1,1,1]),8:(2,3,[1,1,0,1]),9:(3,2,[1,0,1])}.get(q,(q,1,[0,1]))
    def digits(a):
        r=[]
        for _ in range(m):r.append(a%p);a//=p
        return r
    vs=[digits(i) for i in range(q)]
    add=np.zeros((q,q),dtype=int);mul=add.copy()
    for a in range(q):
        for b in range(q):
            ad=[(x+y)%p for x,y in zip(vs[a],vs[b])]
            add[a,b]=sum(x*p**j for j,x in enumerate(ad))
            pr=[0]*(2*m)
            for i in range(m):
                for j in range(m):pr[i+j]=(pr[i+j]+vs[a][i]*vs[b][j])%p
            for i in range(2*m-2,m-1,-1):
                scale=pr[i]
                for j in range(m+1):pr[i-m+j]=(pr[i-m+j]-scale*poly[j])%p
            mul[a,b]=sum(pr[i]*p**i for i in range(m))
    return add,mul

Path('heads').mkdir(exist_ok=True)
for q in (4,5,7,8,9,11,13):
    add,mul=field(q)
    points=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,a) for a in range(q)]+[(0,0,1)]
    inc=np.array([[add[add[mul[x[0],y[0]],mul[x[1],y[1]]],mul[x[2],y[2]]]==0 for x in points] for y in points],dtype=float)
    assert np.all(inc.sum(axis=0)==q+1)
    for t in (4,5,6):
        r=milp(-np.ones(len(points)),integrality=np.ones(len(points)),bounds=Bounds(0,1),constraints=LinearConstraint(inc,0,t-1),options={'time_limit':12})
        if r.x is None:continue
        selected=[pt for pt,x in zip(points,r.x) if x>.5]
        mask=np.array([x>.5 for x in r.x],dtype=float)
        assert (inc@mask<=t-1+.1).all()
        name=f'heads/t{t}_q{q}_s3.txt'
        Path(name).write_text(''.join(' '.join(map(str,pt))+'\n' for pt in selected))
        print(name,'k',len(selected),'optimal',r.success,flush=True)
