#!/usr/bin/env python3
"""Exact n=4 degree 2k-1 test via Catalan star elimination. Rational equations, not a floating solver."""
from pathlib import Path
from math import comb,lcm,gcd
from functools import lru_cache
from itertools import product,permutations,combinations
from fractions import Fraction as F
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix as DM
from sympy import ZZ
import sys,json,time
def parts(n,t,lo=0):
 if not n:yield ();return
 for x in range(lo,t//n+1):
  for y in parts(n-1,t-x,x):yield (x,)+y
@lru_cache(None)
def cat(r):return comb(2*r,r)//(r+1)
masks=[(d,(-1)**sum(d)) for d in product(range(2),repeat=4)]
def solve(k,save=True,mode=None):
 L=k-1; cap=L-6
 if cap<0:print(k,'FAIL degree cap',flush=True);return False
 shapes=sorted(parts(4,cap),key=lambda a:(sum(a),a));ix={a:i for i,a in enumerate(shapes)};rows=[]
 den=lcm(*(cat(r)for r in range(1,L)));weights=[den//cat(m-1) for m in range(2,L+1)]
 for i in range(1,L//2+1):
  for j in range(i,L-i+1):
   rem=L-i-j
   for t in range(rem//2+1):
    v=(i,j,t,rem-t);row=defaultdict(int)
    for r in range(1,i+1):
     for s in range(1,j+1):
      a=(i-r,j-s,v[2],v[3]);w=cat(r-1)*cat(s-1)*weights[r+s-2]
      for dm,sg in masks:
       b=tuple(x-y for x,y in zip(a,dm))
       if min(b)<0 or sum(b)>cap:continue
       row[ix[tuple(sorted(b))]]+=sg*w
    if any(row.values()):
     g=gcd(*row.values());rows.append([row.get(x,0)//g for x in range(len(shapes))])
 N=len(shapes);start=time.monotonic()
 if not rows:rows=[[0]*N]
 if mode is not None:return mode(k,shapes,rows)
 A=DM.from_list([r+[0] for r in rows]+[[1]+[0]*(N-1)+[1]],ZZ).to_sparse();R,d,piv=A.rref_den(method='FF')
 if N in piv:print(k,2*k-1,'NO',len(rows),N,len(piv)-1,round(time.monotonic()-start,3),flush=True);return False
 sm=R.to_dok();x=[0]*N
 for i,j in enumerate(piv):x[j]=int(sm.get((i,N),0))
 g=gcd(int(d),*x);dd=int(d)//g;x=[b//g for b in x]
 if dd<0:dd=-dd;x=[-a for a in x]
 assert x[0]==dd and all(not sum(v*z for v,z in zip(row,x)) for row in rows)
 print(k,2*k-1,'YES',len(rows),N,len(piv),round(time.monotonic()-start,3),'terms',sum(bool(a) for a in x),flush=True)
 if save:
  jc=dict(n=4,k=k,D=2*k-1,normalization=dd,catalan_R=[(a,c) for a,c in zip(shapes,x) if c])
  p=Path(__file__).parent/'certificate_examples'/f'catalan_four_k{k}_D{2*k-1}.json';p.write_text(json.dumps(jc,separators=(',',':'))+'\n')
 return True
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  if solve(k) and '--first' in sys.argv:break
