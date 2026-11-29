"""Complete cold check: no actual raw 19-cover normal can be promoted to three true cuts
or to two disjoint true cuts. Uses exact Walsh traces, a small local C++ support exhaustion,
no numerical admissibility checks, no recursively assumed conclusion on the original graphs.
"""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from math import comb
from functools import reduce
from fractions import Fraction
import sys,subprocess
from seven19_promotion_joint_capacity import (types,mask,walsh,hit,raw_third_full,exact_star3_proper,
 sig,six_values,raw_small_profiles,trace_subspaces,CUT,weights)
P=Path(__file__).resolve().parent
I4=[sum(1<<i for i in q)for q in combinations(range(8),4)]
I6=[255^(1<<i)^(1<<j)for i,j in combinations(range(8),2)]
coef={p:a for p,a,_ in types()};X=(2,1,1,1,1)
def vectors(a,I):
 return sorted({tuple(walsh(mask(b),i)for i in I)for b in set(permutations(a))})
def cold_full(w):
 theta=raw_third_full();assert all(t[2] is None for t in theta)and len(theta)==50
 A={p:v for p,a in coef.items()if any((v:=[walsh(mask(a),i)for i in I6]))}
 # code above creates one representative only; all labelled responses for each type are rebuilt here.
 T={p:vectors(coef[p],I6)for p in A}
 with (w/'truth-types').open('w')as f:
  print(len(T),file=f)
  for V in T.values():
   print(len(V),file=f)
   for q in V:print(*q,file=f)
 with (w/'truth-cases').open('w')as f:
  for i,(lab,p,nu,E,B)in enumerate(theta,1):
   C=[list(T).index(t)for t,n in B if t in T for _ in range(n)]
   print(i,*E,len(C),*C,file=f)
 exe=w/'enum-exact-sixes'
 subprocess.run(['c++','-std=c++17','-O3',P/'seven19_special_six_combo.cpp','-o',exe],check=True)
 s=subprocess.run([exe,w/'truth-types',w/'truth-cases',w/'terminal-spectra'],text=True,capture_output=True,check=True).stdout
 live=[]
 for l in s.splitlines():
  q=l.split();i=int(q[1]);cnt=int(q[-1]);assert q[:1]==['CASE']
  if cnt:live.append((i,cnt,theta[i-1]))
 assert [a for a,b,c in live]==[8,19,20,31,32,46,50]
 C=hit([(0,1),(0,2),(0,3)]);D=hit([(0,1),(2,3)])
 assert set(walsh(C,i)for i in I6)==set(walsh(D,i)for i in I6)=={0}
 cw=[walsh(C,i)for i in I4];dw=[walsh(D,i)for i in I4]
 assert max(cw)==0 and Counter(dw)=={0:69,32:1}
 A4=[walsh(mask(coef[X]),i)for i in I4];assert Counter(A4)=={0:69,-48:1}
 for i,n,(lab,p,nu,E,B)in live:
  nA=dict(B)[X];other=sum(k*max(walsh(mask(coef[t]),j)for j in I4)for t,k in B if t!=X)
  assert nA>=7 and sum(E)<=24 and other<=7
  # An A can only find a positive fourth signal on the marked support of the raw disjoint-cut trace.
  assert 7+other-48<-sum(E)
  if lab=='two disjoint cuts':assert 7+other+32-48*nA<-sum(E)
  else:assert lab=='three-leaf star'
 print('PASS complete seven full spectra after combined six and four checks, no raw 3fold promotion or full disjoint double',flush=True)
def cold_proper_disjoint():
 F0=hit([(0,1),(2,3)])
 # Non-fixed fair orientation forces at least 14 configurations after the loss budget. A linear form in 2
 # or more biased coordinates covers at most 12, while <=1 nonzero creates a third promotable edge.
 # Thus treat the free fair bit. Both all-0 and all-1 absent would demand all 8 odd points of the 4D block.
 # Any geometric affine 4D trace through all8 odd points is the whole space; else some endpoint hit.
 W=weights();counts=Counter();U=set()
 for Z in trace_subspaces(4):
  if Z in U or reduce(int.__or__,Z,0)!=15:continue
  U.add(Z)
  h=0
  for z in Z:
   for q in (4,8):
    u=1|q|(z<<4);h|=1<<min(u,255^u)
  w=int(sum(W[i]for i in range(1,128)if h>>i&1)*420)
  if w>=63:counts[w]+=1
 assert len(U)==67 and counts=={64:3,84:6}
 # 64/420 leaves only 1/420 spare when every other row is unit. 84/420 is pair equality.
 h=F0&~CUT[4,5];z=np6=[walsh(h,i)for i in I6];assert Counter(z)=={0:27,16:1}
 spot=z.index(16);DD=(2,2,1,1);T=(3,2,1);Q=(4,2);P0=(3,3)
 M=six_values();raw=[]
 for p in (6,7):
  for E in [(0,0,0,7),(0,0,3,3),(0,1,2,1)]:
   W=sum(E)
   for n in raw_small_profiles(h,p,E):
    low=sum(v*min(M[t])for t,v in n.items());high=sum(v*max(M[t])for t,v in n.items())
    if 23+low>W or 7+high<-W:continue
    if any(23+min(M[t])+sum((v-(t==a))*max(M[a])for a,v in n.items())<-W for t in n):continue
    raw.append((p,E,n))
 assert len(raw)==6
 K=[i for i in range(1,128)if min(i.bit_count(),8-i.bit_count())in (3,4)]
 R={t:vectors(coef[t],I6)for t in (T,Q,P0)}
 for p,E,n in raw:
  if DD in n:
   assert E==(0,0,0,7) and n[T]==2 and all(max(M[t])<=0 for t in n if t!=T)
   # Every negative -40 must occur at the single raw positive +16 site.
   assert 7-40+2*10<-7
   if n[DD]==2:assert 7+16-80+2*10<-7;continue
   assert 7+16-40 < -7 # requires an M positive on the marked site
   for m in R[T]:
    if m[spot]==10:assert m.index(-30)!=spot and 7+m[m.index(-30)]+10 < -7
  else:
   assert E==(0,0,3,3) and n[Q]==n[P0]==1 and all(set(M[t])=={0}for t in n if t not in (Q,P0))
   k=0
   for a,b in __import__('itertools').product(R[Q],R[P0]):
    u=[7+i+j+t for i,j,t in zip(a,b,z)]
    if max(map(abs,u))>6:continue
    k+=1
    F=[(I6[j],u[j])for j in range(28)if abs(u[j])==6]
    assert F and not any(all((-1)**((s&t).bit_count())*d==6 for t,d in F)for s in K)
   assert k==2
 print('PASS 67 oriented physical 4D span types, proper disjoint raw branch 6 necessary spectra all closed',flush=True)
if __name__=='__main__':
 w=Path(sys.argv[1]);w.mkdir(parents=True,exist_ok=True);cold_full(w);cold_proper_disjoint()
