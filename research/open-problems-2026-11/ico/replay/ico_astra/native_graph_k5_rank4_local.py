"""Native local linear equations on either shore of the actual rank4 body. Full quotient-spanning preimages force these equations on all nine source columns. Every actual null condition is evaluated modulo a good split prime only in conditions giving lower bounds on exact rank."""
from pathlib import Path
from residual_screen import *
from itertools import combinations
from collections import Counter
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph'
def null(A):
 if not A:return []
 a=[list(r)for r in A];n=len(a[0]);p=[];h=0
 for i in range(n):
  j=next((j for j in range(h,len(a))if a[j][i]!=O),None)
  if j is None:continue
  a[h],a[j]=a[j],a[h];s=a[h][i];a[h]=[div(v,s)for v in a[h]]
  for j in range(len(a)):
   if j!=h and a[j][i]!=O:s=a[j][i];a[j]=[sub(x,mul(s,v))for x,v in zip(a[j],a[h])]
  p.append(i);h+=1
 N=[]
 for j in range(n):
  if j in p:continue
  w=[O]*n;w[j]=U
  for i,r in enumerate(p):w[r]=neg(a[i][j])
  assert all(dot(x,w)==O for x in A);N.append(w)
 return N
S=[[tuple(x)for x in r]for r in json.load((t/'K5rank4_poly.json').open())['matrix']];V=[S,list(zip(*S))];pr=1009;root=next(i for i in range(pr)if(i*i-i-1)%pr==0)
def mod(q):
 def f(x):return (Q(x).numerator%pr)*pow(Q(x).denominator,-1,pr)%pr
 return(f(q[0])+root*f(q[1]))%pr
with(t/'K5rank4Lokal.dat').open('w')as f:
 for side,B in enumerate(V):
  m,n=len(B),len(B[0]);A=[];g=[]
  for j in range(n):
   idx=[i for i in range(m)if B[i][j]==O];cs=null(list(zip(*(B[i]for i in idx))));assert len(cs)+3==len(idx)
   for cv in cs:
    s=[O]*m
    for i,v in zip(idx,cv):s[i]=v
    A.append(s);g.append(j)
  rank=matrix_rank(A);assert all(dot(r,c)==O for r in A for c in zip(*B));print('side',side,m,n,'native eq',len(A),'rank',rank,'full balanced cone ambient dimension',m-rank,'non-simple physical vertices',len(set(g)),flush=True)
  print(m,n,len(A),pr,file=f);print(*[sum(1<<i for i,a in enumerate(c)if a!=O)for c in zip(*B)],file=f)
  for r,j in zip(A,g):print(j,*(mod(q)for q in r),file=f)
