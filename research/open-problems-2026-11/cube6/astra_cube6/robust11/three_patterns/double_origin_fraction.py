"""Exact rational tagged two-anchor certificates: build only ordinary one-star x balanced block orbit sums, obtain proposals by an LP, reconstruct selected rational weights and verify all integer coefficients."""
from itertools import combinations
from functools import cache
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json,numpy as np,sys
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
@cache
def block(c):
 n=len(c);z=[Counter()for _ in range(n+1)];z[0][0]=1
 for v in c:
  for k in range(n,0,-1):
   for u,m in z[k-1].items():z[k][u+v]+=m
 return z
@cache
def stars(n):
 if n<2:return []
 return sorted(set(tuple(sorted([2-s]+[1]*s+[0]*(n-1-s)))for s in range(1,n)))
@cache
def balance(n):return [tuple([-1]*k+[0]*(n-2*k)+[1]*k)for k in range(n//2+1)]
def rat_solve(mat,b,ids,real):
 rr=[[F(row[i])for i in ids]+[F(y)]for row,y in zip(mat,b)];m=len(ids);i=0;piv=[]
 for j in range(m):
  h=next((k for k in range(i,len(rr))if rr[k][j]),None)
  if h is None:continue
  rr[h],rr[i]=rr[i],rr[h];v=rr[i][j];rr[i]=[z/v for z in rr[i]]
  for k in range(len(rr)):
   if k!=i and rr[k][j]:
    t=rr[k][j];rr[k]=[z-t*w for z,w in zip(rr[k],rr[i])]
  piv.append(j);i+=1
 if any(r[-1] for r in rr[i:]):return None
 x=[F(float(real[h])).limit_denominator(10**7)for h in ids]
 for k,j in enumerate(piv):x[j]=rr[k][-1]-sum(rr[k][h]*x[h]for h in range(m)if h not in piv)
 if min(x)<0 or any(sum(row[id]*z for id,z in zip(ids,x))!=bt for row,bt in zip(mat,b)):return None
 return x
def solve(a,b):
 xx=[*[(c,d)for c in balance(a)for d in stars(b)],*[(c,d)for c in stars(a)for d in balance(b)]];K=[(i,j)for i in range(a//2+1)for j in range(b//2+1)if (i,j)!=(0,0)];B=[comb(a,i)*comb(b,j)for i,j in K];M=[]
 for i,j in K:
  M.append([sum(v*block(d)[j][1-t]for t,v in block(c)[i].items())for c,d in xx])
 Af=np.array(M,dtype=float)/np.array(B,dtype=float)[:,None];rng=np.random.default_rng(a*237+b);ans=None
 for k in range(4):
  r=linprog(np.zeros(len(xx))if not k else rng.uniform(-1,1,len(xx)),A_eq=Af,b_eq=np.ones(len(B)),bounds=(0,None),method='highs')
  if not r.success:break
  for eps in [1e-8,1e-10,1e-6]:
   ids=np.flatnonzero(r.x>eps).tolist();x=rat_solve(M,B,ids,r.x)
   if x is not None:ans=list(zip(ids,x));break
  if ans is not None:break
 if ans is None:return None,r.message
 G=sum(F(1,j)for j in range(1,a+b))-F(1,a*comb(a+b-1,a));assert sum(x for _,x in ans)==G
 return [(xx[i],str(x))for i,x in ans if x],str(G)
N=int(sys.argv[1]);J={}
for n in range(2,N+1):
 for a in range(1,(n+1)//2+1):
  b=n+1-a;x,y=solve(a,b)
  print('n',n,'split',a,b,'sizes'if x else'NOT-CERTIFIED',len(x)if x else y,'mass',y if x else'-',flush=True)
  if x:J[str(n)+','+str(a)]=x
 (p/f'double-unit-punctures-through{N}.json').write_text(json.dumps(J,separators=(',',':')))
