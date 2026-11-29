"""Exact verification: all 243 six-cube S7 shapes x all 42 marked even supports, all small box corners, sign counts."""
from pathlib import Path
from itertools import combinations,product
from math import comb,gcd
from collections import Counter,defaultdict
from fractions import Fraction as Q
root=Path(__file__).resolve().parents[2]
src=root/'astra_clifton4/real_orbits6.tsv';shapes=set()
for l in src.read_text().splitlines():
 d,*a,h=map(int,l.split());shapes.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(shapes)==243
marks=[(sum(1<<i for i in v),r)for r in (2,3) for v in combinations(range(7),2*r)]
eq=Counter();planeq=set()
for d,a in shapes:
 masks=[v for v in range(64)if sum(x for i,x in enumerate(a)if v>>i&1)==d];c=len(masks)
 iscut=a.count(0)==5 and a.count(d)==2
 assert c<=32 and (c==32)==iscut
 for mk,r in marks:
  cnt=comb(2*r,r);sgn=sum((-1)**((v&mk).bit_count()) for v in masks)
  lhs=(2**(2*r-1)-cnt)*abs(sgn);rhs=cnt*(32-c);assert lhs<=rhs
  q=sum(1<<i for i,z in enumerate(a)if z);scale={abs(z)for z in a if z}
  central=mk==q and len(scale)==1
  assert (lhs==rhs)==(iscut or central)
  if central:
   neg=sum(z<0 for z in a);maybeunit=d==1 and max(a)==1
   assert ((sgn>0)==((neg+r)%2==0)) and len(masks)*4**r==64*cnt
   assert maybeunit==(neg==r-1)
   eq[r,'+'if sgn>0 else '-']+=1;planeq.add((r,neg,sgn))
print('PASS',len(shapes),'S7 orbit shapes x',len(marks),'marks (every placement of 223559 maximal real traces); center coefficient profiles',sorted(planeq))
for r in range(2,7):
 n=2*r;signs=Counter()
 for m in range(1<<(n-1)):
  z=m.bit_count()
  if z!=r:signs[(-1)**(z+r)]+=1
 assert signs=={1:2**(n-2)-comb(n,r)//2,-1:2**(n-2)}
print('PASS independent normalized orientation counts at degrees 4,6,8,10,12')
def det(a):
 (x,y,z),(b,c,d),(f,g,h)=a
 return x*(c*h-d*g)-y*(b*h-d*f)+z*(b*g-c*f)
for k in range(9):
 facets=[((-1,-1,-1),-k),((-1,1,1),k),((1,-1,1),k),((1,1,-1),k)]
 planes=facets+[(tuple(int(i==j)for i in range(3)),z)for j in range(3)for z in range(k+1)]
 vertices=set()
 for eq in combinations(planes,3):
  a,b=list(zip(*eq));den=det(a)
  if not den:continue
  t=tuple(Q(det([tuple(b[u]if v==i else a[u][v] for v in range(3))for u in range(3)]),den)for i in range(3))
  if any(sum(w*z for w,z in zip(v,t))>h for v,h in facets):continue
  assert all(x.denominator==1 for x in t);twox=(sum(t)-k,)+tuple(2*x-sum(t)+k for x in t);assert min(twox)>=0 and sum(twox)==2*k
  assert all((twox[i]+twox[j])%2==0 for i,j in combinations(range(4),2));vertices.add(t)
 print('k',k,'certified feasible integer-box vertex arrangements',len(vertices))
print('PASS tetrahedron / all integer box walls up to k=8; twice all local directions and all graphical weights integer')
