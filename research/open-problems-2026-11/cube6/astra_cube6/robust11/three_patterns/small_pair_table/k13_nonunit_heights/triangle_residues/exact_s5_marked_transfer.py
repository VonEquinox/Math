"""A linear trade, not asserted to be a nonnegative improvement of any fixed 32-sheet cover. Solve exact small column HNF with integral record of each elementary operation."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter
from fractions import Fraction
from math import gcd,lcm
import json
from sympy import Matrix
p=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);L=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));R={tuple(1-a.count(i)for i in I)for a in combinations_with_replacement(I,5)}
def bez(x,y):
 if not y:return(abs(x),1 if x>=0 else -1,0)
 d,a,b=bez(y,x%y);return d,b,a-b*(x//y)
def mat(G):
 rows=[];r=R.copy();l=set(L);ts=[]
 while r:
  v=min(r);o={tuple(v[g[i]]for i in I)for g in G};r-=o;rows.append(sorted(o))
 while l:
  t=min(l,key=lambda s:(len(s),s));ts.append(t);l-={tuple(sorted(g[i]for i in t))for g in G}
 V=Matrix([[sum(sum(v[i]for i in t)==1for v in o)for o in rows]for t in ts]);target=Matrix([5 if t==q else -1 if len(t)==3 and not set(t)&set(q)else 0 for t in ts]);return rows,ts,V,target
def solve(V,w):
 h,n=V.shape;cols=[list(V[:,j])+[int(i==j)for i in range(n)]for j in range(n)];k=n-1
 for i in range(h-1,-1,-1):
  z=next((j for j in range(k,-1,-1)if cols[j][i]),None);assert z is not None;cols[z],cols[k]=cols[k],cols[z]
  for j in range(k):
   if not cols[j][i]:continue
   x=cols[k];y=cols[j];a,b=int(x[i]),int(y[i]);g,u,v=bez(a,b)
   cols[k]=[u*k+v*l for k,l in zip(x,y)];cols[j]=[-(b//g)*k+(a//g)*l for k,l in zip(x,y)];assert cols[k][i]==g and not cols[j][i]
  if cols[k][i]<0:cols[k]=[-x for x in cols[k]]
  k-=1
 H=Matrix([x[:h]for x in cols[k+1:]]).T;coeff=H.inv()*w;den=lcm(*(v.q for v in coeff));x=Matrix([u[h:]for u in cols[k+1:]]).T*(coeff*den);assert V*x==w*den
 # Reduce an arbitrary integer representation using elementary lattice reductions (optional; exact).
 zs=[Matrix(u[h:])for u in cols[:k+1]];assert all(V*u==Matrix.zeros(h,1)for u in zs)
 for _ in range(150):
  change=False
  for u in sorted(zs,key=lambda g:g.dot(g)):
   j=round(x.dot(u)/u.dot(u))
   if j and (x-j*u).dot(x-j*u)<x.dot(x):x-=j*u;change=True
  if not change:break
 assert V*x==w*den;return int(den),[int(i)for i in x]
for name,G,m in [('s5',[q+b for b in permutations(I[2:])],3),('s2s5',[a+b for a in permutations(q)for b in permutations(I[2:])],6)]:
 O,T,V,target=mat(G);d,X=solve(V,target);assert d==m
 for S in L:
  k=sum(x*sum(sum(c[i]for i in S)==1for c in o)for o,x in zip(O,X));assert k==(5*m if S==q else -m if len(S)==3 and not set(S)&set(q)else 0)
 print('PASS signed orbit transfer',name,'minimal multiple',d,'rows in each side (not optimized)',sum(n*len(o)for n,o in zip(X,O)if n>0),'rank',V.rank(),V.shape,flush=True)
 (p/('five-trade-'+name+'.json')).write_text(json.dumps({'m':d,'orbit_multipliers':[(list(o[0]),x)for o,x in zip(O,X)if x]},separators=(',',':')))

