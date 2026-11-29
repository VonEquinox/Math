"""Exact facet contact of the 4D graph hull conv{(p,l_+(p))}. Do not identify its extension complexity with rank+ of the 24x30 derived matrix unless all intrinsic facets are present up to nonnegative Farkas combination. Independent upper/lower relation is nested-polytope otherwise."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction
import json,numpy as np
from scipy.spatial import ConvexHull
from residual_screen import mul,sub,add,sign,div,matrix_rank
p=Path(__file__).resolve().parent;T=p/'nativeGraph';z=json.load((T/'forced233699955_1.json').open());S=[[tuple(v)for v in r]for r in z['S']];Y=json.load((p.parent/'ico_mining/ico_exact.json').open())['vertices'];G=[[*map(tuple,Y[j]),s,(1,0)]for j,s in zip(z['columns'],next(r for r in S if sum(v!=(0,0)for v in r)==10))];fl=lambda s:s[0]+(1+5**.5)/2*s[1];X=np.array([[fl(v)for v in g[:4]]for g in G]);H=ConvexHull(X);zero=(0,0)
def null(rows):
 a=[g.copy()for g in rows];pi=[];n=len(a);m=len(a[0]);h=0
 for j in range(m):
  k=next((k for k in range(h,n)if a[k][j]!=zero),None)
  if k is None:continue
  a[k],a[h]=a[h],a[k];v=a[h][j];a[h]=[div(x,v)for x in a[h]]
  for t in range(n):
   if t!=h and a[t][j]!=zero:
    v=a[t][j];a[t]=[sub(x,mul(v,y))for x,y in zip(a[t],a[h])]
  pi.append(j);h+=1
  if h==n:break
 if len(pi)!=m-1:return None
 v=next(j for j in range(m)if j not in pi);g=[zero]*m;g[v]=(1,0)
 for t,i in enumerate(pi):g[i]=sub(zero,a[t][v])
 return g
def exact(t):
 a=null([G[i]for i in t])
 if a is None:return None
 d0=[]
 for g in G:
  x=zero
  for u,v in zip(a,g):x=add(x,mul(u,v))
  d0.append(sign(x))
 if max(d0)*min(d0)<0:return None
 return sum(1<<j for j,x in enumerate(d0)if x==0)
F={v for t in H.simplices if(v:=exact(t))is not None};Z=[sum(1<<j for j,x in enumerate(r)if not any(x))for r in S];print('independently signed graph-hull facet *lower* count (Qhull successes exact, completeness pending)',len(F),'zero masks of coefficient rows match',sum(r in F for r in Z),'missing honest facets',len(F-set(Z)),'multiplicities',dict(Counter(s.bit_count()for s in F)),flush=True);print('row zeros sizes',dict(Counter(s.bit_count()for s in Z)),flush=True)
