"""Positive integral primitive optimum in the first cut-free dimension. Young blocks construction only, exact output replay."""
from itertools import combinations,product
from functools import cache
from math import prod,factorial,comb
from collections import Counter
import numpy as np,json,sys,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
from eleven_mixed_min import parts
from pathlib import Path
warnings.filterwarnings('ignore')
P=Path(__file__).parent
@cache
def ps(v,s):
 n=len(v);size=factorial(n)//prod(factorial(i)for i in Counter(v).values());W=Counter(sum(v[j]for j in z)for z in combinations(range(n),s));den=comb(n,s);assert all(size*c%den==0 for c in W.values());return {k:size*c//den for k,c in W.items()}
@cache
def divide(v,bb):
 if len(bb)==1:return[(v,)]
 n=bb[0];V=set(combinations(v,n));D=[]
 for w in V:
  c=Counter(v);c.subtract(w);q=tuple(sorted(x for x,z in c.items()for _ in range(z)))
  for H in divide(q,bb[1:]):D.append((w,)+H)
 return sorted(D)
def go(bb,q,tim):
 N=sum(bb);assert N==11;k=2520*q;sh=[c for c in product(*(range(b+1)for b in bb))if any(c) and c<=tuple(n-z for n,z in zip(bb,c))];cols=[];B=[];R=[]
 for v in parts(9):
  if max(v)==1:continue
  a=tuple(sorted([1-i for i in v]+[1]*(N-len(v))))
  for H in divide(a,tuple(bb)):
   z=[]
   for s in sh:
    Z=Counter({0:1})
    for x,j in zip(H,s):
     W=Counter()
     for kk,kv in ps(x,j).items():
      for l,u in Z.items():W[l+kk]+=kv*u
     Z=W
    z.append(Z[1])
   M=max(z)
   if M>k:continue
   cols.append(z);B.append(H);R.append(k//M)
 A=np.array(cols,dtype=int).T;h=np.repeat(k,len(A));res=milp(np.zeros(len(B)),integrality=np.ones(len(B)),bounds=Bounds(0,R),constraints=LinearConstraint(A,h,h),options=dict(time_limit=tim,threads=1,mip_rel_gap=1.))
 if res.x is None:return print('none',bb,q,res.status,A.shape,flush=True)
 u=np.rint(res.x).astype(int);assert min(u)>=0 and np.all(A@u==k);O=[(b,int(t))for b,t in zip(B,u)if t]
 f=P/'certificate_examples'/('cutless10_k%d_Y%s.json'%(k,'_'.join(map(str,bb))));f.write_text(json.dumps(dict(n=10,k=k,m=7381*q,blocks=bb,orbits=O),separators=(',',':'))+'\n');print('YES',bb,q,len(O),flush=True)
if __name__=='__main__':go(tuple(map(int,sys.argv[1].split(','))),int(sys.argv[2]),int(sys.argv[3]))
