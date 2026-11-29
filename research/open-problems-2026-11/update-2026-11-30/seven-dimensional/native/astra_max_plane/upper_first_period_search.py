#!/usr/bin/env python3
"""Find explicit LP-optimal positive systems at the first arithmetically possible k. Nonexistence is never inferred from solver."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from star_period_search import variants,comp
def run(n,d,groups,lim):
 tau=d*sum(F(1,s)for s in range(d,n+1));k=tau.denominator;m=tau.numerator
 T=set()
 for j in range(n-d+1):
  for a in comp(n,j):T.add(tuple(1-x for x in a))
 for p in range(1,n+1):
  h=d*p-1
  if p+h>n:continue
  for A in combinations(range(n),p):
   for B in combinations([i for i in range(n)if i not in A],h):
    T.add(tuple(d*d if i in A else -d if i in B else 0 for i in range(n)))
 P=np.array([[s>>i&1 for i in range(n)] for s in range(1<<n)],dtype=np.int16);U=P.sum(1)>=d
 for name in groups:
  if name.startswith('shift'):
   cyc=[list(map(int,w)) for w in name[5:].split('_')]
   imgs=[];perm=list(range(n))
   while perm not in imgs:
    imgs.append(perm);v=perm.copy()
    for e in cyc:
     for i,j in zip(e,e[1:]+e[:1]):v[i]=perm[j]
    perm=v
   canon=lambda z:min(tuple(z[i]for i in v)for v in imgs)
  else:canon=(lambda z:z) if name=='none' else variants(n-1,name)
  col=defaultdict(list)
  for v in sorted(T):col[canon(v)].append(v)
  group=list(col.values())
  B=np.array([np.sum(P@np.array(h,dtype=np.int16).T==d,axis=1) for h in group],dtype=np.int32).T
  assert not np.any(B[~U]); B=B[U];r=np.array([len(h)for h in group]); A=np.r_[r[None,:],B];rhs=np.array([m]+[k]*len(B));ids=np.unique(A,axis=0,return_index=True)[1];C=A[ids].astype(float)
  res=milp(np.zeros(len(group)),integrality=np.ones(len(group)),constraints=LinearConstraint(C,rhs[ids],rhs[ids]),bounds=Bounds(0,m//r),options=dict(time_limit=lim,threads=1,presolve=True,mip_rel_gap=0.0))
  print(n,d,k,m,name,C.shape,'status',res.status,'candidate',res.x is not None,flush=True)
  if res.x is None:continue
  x=np.rint(res.x).astype(int);assert min(x)>=0 and np.array_equal(A@x,rhs)
  hs=[{'c':list(v),'b':d,'multiplicity':int(a)}for h,a in zip(group,x) if a for v in h]
  cert=dict(n=n,d=d,k=k,size=m,symmetry=name,planes=hs)
  dir=Path(__file__).parent/'certificate_examples'; (dir/f'upper_first_n{n}_d{d}_k{k}.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
  return True
 return False
if __name__=='__main__':
 n,d,lim=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
 groups=sys.argv[4:] or ['Sall']+['P'+','.join(map(str,x)) for x in [(n-j,j)for j in range(1,n//2+1)]]+[f'fix{n-2}',f'dihe{n}',f'cycle{n}',f'dihe{n-1}',f'cycle{n-1}',f'fix{n-3}','none']
 run(n,d,groups,lim)
