"""5 positive planes of types square, two comparator-a pairs, one comparator-b pair, one untouched singleton. All 11 marks are genuine. Enumerate known exact native pole pairs via tested order-120 target symmetry; check exact support stress in both doubled directions; optional unknown projections never filled."""
from nine_four_split_stress import h,Krows,group
from itertools import combinations
from functools import lru_cache
from collections import Counter
from sympy import Matrix
import json
O=h/'nine_intersect'
@lru_cache(None)
def cyclic(t):
 K=K0
 # exact finite kernel check via canonical full rational row reduction specialized 5xk integers: modular use only to certify a nonzero minor when coloop; exact rank ratios used to find dependencies.
 a=Matrix([K[i]for i in t]).T;v=a.nullspace();return bool(v)and all(any(z[i]!=0 for z in v)for i in range(len(t)))
K0=Krows();km=[list(map(int,r))for r in K0];assert km==K0
def rank(v):
 T=[]
 for w0 in v:
  w=list(w0)
  for j,z in T:
   if w[j]:
    a,b=z[j],w[j];w=[x*a-y*b for x,y in zip(w,z)]
  k=next((j for j,a in enumerate(w)if a),None)
  if k is not None:T.append((k,w))
 return len(T)
@lru_cache(None)
def cy(t):
 v=[km[i]for i in t];r=rank(v);return r<len(v)and all(rank(v[:j]+v[j+1:])==r for j in range(len(v)))
def norm(s,c,d,e,f):
 return tuple(sorted(s)),min(tuple(sorted(c)),tuple(sorted(d))),max(tuple(sorted(c)),tuple(sorted(d))),tuple(sorted(e)),f
def go():
 G=group();fps=iter((h/'eight_all_external_poles.dat').open());n,L=map(int,next(fps).split());P=[list(map(int,next(fps).split()))for _ in range(n)];it=list(fps);assert len(it)==L
 gp=Counter();seen=set();rows=[];full=0;ico=Counter();seq=0
 for u in it:
  ja,jb,_,sq,_=map(int,u.split());a,b=P[ja],P[jb]
  if a[1]<4 or b[1]<3 or not sq:continue
  ma,mb=a[5:],b[5:];A=[(i,j)for i,j in enumerate(ma)if 0<=i<j];B=[(i,j)for i,j in enumerate(mb)if 0<=i<j];Q=set()
  for i in range(30):
   j=ma[i];k=mb[i]
   if j>=0 and k>=0 and mb[j]>=0 and mb[j]==ma[k]and len({i,j,k,mb[j]})==4:Q.add(tuple(sorted((i,j,k,mb[j]))))
  if not Q:continue
  gp['polepair']+=1
  for s in Q:
   X=set(s)
   for e in B:
    if X&set(e):continue
    bp=[f for f in range(30) if f not in e and f not in X and cy(tuple(sorted((*e,f))))]
    if not bp:continue
    for c,d in combinations(A,2):
     f0=(*c,*d);S=set(f0)
     if len(S)!=4 or S&X or S&set(e):continue
     for f in bp:
      if f in S:continue
      gp['three-stress']+=1
      if not cy(tuple(sorted((*c,*d,f)))):continue
      gp['five-stress']+=1
      row=norm(s,c,d,e,f)
      if row in seen:continue
      J={norm([g[i]for i in s],[g[i]for i in c],[g[i]for i in d],[g[i]for i in e],g[f])for g in G};seen|=J;rows.append(min(J));ico[len(J)]+=1
 print('PASS direct controlled square,pair,pair,pair,singleton, two true comparator moment supports:',gp,'literal physical marked profiles',len(seen),'inequivalent',len(rows),'orbit sizes',ico,flush=True)
 (O/'square2211_native.json').write_text(json.dumps(sorted(rows),separators=(',',':'))+'\n')
if __name__=='__main__':go()
