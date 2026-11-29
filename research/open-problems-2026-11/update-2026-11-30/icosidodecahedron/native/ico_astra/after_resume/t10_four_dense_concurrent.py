"""Exact small CAD in s and q for 3 concurrent and 1 transverse planes,
each containing five slots and needing at least three short circuits."""
from itertools import combinations,product
from collections import Counter
import math,sympy as p
s,q=p.symbols('s q', real=True)
I=list(combinations(range(10),3));II=list(combinations(range(10),2));IIII=list(combinations(range(10),4))
def det(x,y,z):return x[0]*(y[1]*z[2]-y[2]*z[1])-x[1]*(y[0]*z[2]-y[2]*z[0])+x[2]*(y[0]*z[1]-y[1]*z[0])
def sign(x):
 x=p.simplify(x);return int(p.sign(x))
base=[(1,0),(0,1),(1,1)]; ctr=Counter();R=set();ser=set()
for a,b,c,d in ((2,2,1,0),(2,2,0,1),(2,1,1,1)):
 for occ in product(*(tuple(combinations((0,1),m)) for m in (a,b,c))):
  slots=[(0,0,1),(0,0,1),(0,0,-1)];on=[];off=[]
  for i,((x,y),o) in enumerate(zip(base,occ)):
   for j,e in enumerate((1,-1)):
    k=len(slots);slots.append((e*x,e*y,0));(on if j in o else off).append(k)
  (on if d else off).append(9)
  assert len(on)==5 and len(off)==2
  for sw,h1,h2 in product((1,-1),repeat=3):
   u=slots+[(sw,sw*s,0)]
   for h,z in zip(off,(h1,h2*q)):u[h]=(*u[h][:2],z)
   db=[p.Poly(p.expand(det(*(u[i]for i in t))),q)for t in I]
   D=[(x.nth(0),x.nth(1))for x in db]
   # All positive-ratio thresholds are graphs of -A(s)/B(s). The vertical
   # order can change only at a zero/pole or a pairwise equality.
   Cd=set(D);pr={p.Poly(s,s),p.Poly(s-1,s)}
   for A,B in Cd:
    for t in (A,B):
     if p.Poly(t,s).degree()>0:pr.add(p.Poly(t,s).monic())
   for (A,B),(C,D0) in combinations(Cd,2):
    t=p.Poly(A*D0-B*C,s)
    if t.degree()>0:pr.add(t.monic())
   Z=sorted({r for X in pr for r in X.real_roots()},key=lambda z:float(z))
   assert all(sign(y-x)>0 for x,y in zip(Z,Z[1:])); assert 0 in Z and 1 in Z
   xs=[x for x in Z if x not in (0,1)]+[Z[0]-1,*[(x+y)/2 for x,y in zip(Z,Z[1:])],Z[-1]+1]
   for x in xs:
    assert sign(x) and sign(x-1)
    dd=[(p.simplify(A.subs(s,x))if hasattr(A,'subs')else A,p.simplify(B.subs(s,x))if hasattr(B,'subs')else B)for A,B in D]
    Y=sorted({p.simplify(-A/B)for A,B in dd if B and sign(A)*sign(B)<0},key=float)
    assert all(sign(v-u)>0 for u,v in zip(Y,Y[1:]))
    qs=([] if not Y else Y+[(r+t)/2 for r,t in zip([0,*Y],Y)]+[Y[-1]+1]) or [1]
    for y in qs:
     assert sign(y)>0
     L=tuple(sign(A+B*y)for A,B in dd)
     tag=(a,b,c,d,tuple(occ),sw,h1,h2,L)
     if tag in ser:continue
     ser.add(tag);ctr['signed sector']+=1
     D1=dict(zip(I,L))
     def at(x,y,z):return (-1)**((x>y)+(x>z)+(y>z))*D1[tuple(sorted((x,y,z)))]
     col={};err=False
     for i,j in II:
      ss=[at(i,j,k)for k in range(10)if i!=k!=j]
      col[i,j]=not any(ss)
      if any(ss)and(min(ss.count(-1),ss.count(1))<2 or ss.count(0)>3):err=True;break
     if err:ctr['plane side rejected']+=1;continue
     P2=[]
     for (i,j),z in col.items():
      if not z:continue
      # For the common z-axis use the known signs. The only other
      # proportional pairs must be opposite within one horizontal class.
      if j>=3 or u[i][2]!=u[j][2]:P2.append((i,j))
     P3=[]
     for i,j,k in I:
      if at(i,j,k) or any(col[a,b]for a,b in ((i,j),(i,k),(j,k))):continue
      z=next(l for l in range(10)if l not in (i,j,k) and at(i,j,l))
      a0,b0,c0=at(i,j,z),at(j,k,z),at(k,i,z)
      if a0==b0==c0:P3.append((i,j,k))
     P4=[]
     for i,j,k,l in IIII:
      a0,b0,c0,d0=at(i,j,k),-at(i,j,l),at(i,k,l),-at(j,k,l)
      if a0 and a0==b0==c0==d0:P4.append((i,j,k,l))
     F=[set((0,1,2,3+2*i,4+2*i))for i in range(3)]+[set(on)]
     T=tuple(sum(set(x0)<=f for x0 in (*P2,*P3))for f in F)
     if min(T)<3:ctr['not all four large']+=1;continue
     N=len(P2)+len(P3)+len(P4);M=len(P2)+len(P3);ctr['accepted T0']+=1; ctr[N,M,len(P2),T]+=1
     if N>=19:R.add((a,b,c,d,tuple(occ),sw,h1,h2,N,M,len(P2),T,L))
print(dict(ctr))
print('maximum N',max(k[0]for k in ctr if isinstance(k,tuple)),'real signed possibilities N>=19',len(R))
