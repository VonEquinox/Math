"""Unimodular elementary column operations give a signed native k=11 template. Add a strictly positive exact 360-cover to make it nonnegative. This is a construction, not a finite-k NO."""
from pathlib import Path
import numpy as np,sympy as sp,json,math,sys
from itertools import combinations
from sympy.polys.matrices.normalforms import _gcdex
from punctured_strict_residue_primal import C,row
p=Path(__file__).resolve().parent;V=[s for s in range(64)if s not in(0,3)];n=len(C);M=sp.Matrix([[row(s,c)for c in C]for s in V]);ids=M.T.rref()[1];A=M[list(ids),:].tolist();A=[[int(t)for t in v]for v in A]+[[int(i==j)for j in range(n)]for i in range(n)];m=len(ids);assert m==60;k=n
def col(i,j,a,b,c,d):
 for r in A:
  s,t=r[i],r[j];r[i]=a*s+b*t;r[j]=c*s+d*t
for i in range(m-1,-1,-1):
 k-=1
 for j in range(k-1,-1,-1):
  if A[i][j]:
   a,b,d=map(int,_gcdex(A[i][k],A[i][j]));r=A[i][k]//d;s=A[i][j]//d;col(k,j,a,b,-s,r)
 if A[i][k]<0:
  for v in A:v[k]*=-1
 assert A[i][k]>0
 for j in range(k+1,n):
  t=A[i][j]//A[i][k]
  if t:
   for v in A:v[j]-=t*v[k]
print('HNF transformations',k,'maxbits',max(abs(b).bit_length()for r in A for b in r),flush=True)
H=sp.Matrix([r[k:]for r in A[:m]]);R=sp.Matrix([r[k:]for r in A[m:]]);assert M[list(ids),:]*R==H
a=[tuple(map(int,l.split()[3:10]))for l in (p/'pair-double-orbits.txt').read_text().splitlines()if l.startswith('G')]
cnts=[4,2,6,2,5,28,1,10,10];deck=np.array([cnts[a.index(tuple(sorted(c[:2])+sorted(c[2:])))]for c in C],dtype=object)
assert min(deck)>0 and all(t==360 for t in list(M*sp.Matrix(deck.tolist()))) and sum(deck)==870
M0=np.array(M.tolist(),dtype=int);H0=(R*H.inv()*60);assert all(v.q==1 for v in H0);T=np.array(H0.tolist(),dtype=object);Eline=(p/'pair-pure-survivors.txt').open();best=None;lim=int(sys.argv[1])if len(sys.argv)>1 else 100
for it,l in enumerate(Eline):
 if it==lim:break
 r=np.full(62,11,dtype=int)
 for v in l.split()[2:]:r[V.index(int(v))]+=1
 v=T@r[list(ids)];assert all(x%60==0 for x in v);x=np.array([int(z//60)for z in v],dtype=object);assert np.array_equal(M0@x,r)and sum(x)==27
 t=max([0]+[int((-xx+gg-1)//gg)for xx,gg in zip(x,deck)])
 if best is None or t<best[0]:best=(t,x,r)
t,x,y=best;K=11+360*t;mm=27+870*t;u=x+t*deck;assert min(u)>=0 and sum(u)==mm and (29*K+11)//12==mm and np.array_equal(M0@u,y+360*t);print('native integer base k',K,'sheets',mm,'amplifying',t,'times','minimum coeff',min(x),'max',max(x),flush=True)
(p/'pair-residue11-signed-lift.json').write_text(json.dumps(dict(k=K,m=mm,depth=t,rows=[(list(c),int(bb),int(vv)) for c,bb,vv in zip(C,deck,x)],demands=list(map(int,y)))))
