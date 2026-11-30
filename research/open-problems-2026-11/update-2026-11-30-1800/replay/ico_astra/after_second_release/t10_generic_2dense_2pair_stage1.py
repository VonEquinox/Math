"""Exact 2-parameter real sign census after two non-root slots are each
single-kernel in four normals' general projective position."""
from itertools import combinations,product
from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
import tempfile,subprocess
P=Path(__file__).resolve().parent
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
def det(a,b,c):return dot(cross(a,b),c)
def sgn(z):return (z>0)-(z<0)
def z(n,t):
 a=[None]*4;a[n]=0;i,j,k=[i for i in range(4)if i!=n]
 a[i]=1;a[j]=t;a[k]=-1-t
 return tuple(a[:3])
roots=[]
for p,q in combinations(range(4),2):
 x=[0]*4;x[p]=1;x[q]=-1;roots.append(tuple(x[:3]))
def ioint(z):
 c=lcm(*(F(y).denominator for y in z));v=tuple(int(y*c)for y in z);g=gcd(*v)
 return tuple(y//g for y in v)
def sector(z):
 return int(z<0)+int(z<-1)
def samples4(k,l):
 SS={}
 for t in (F(-2),F(-1,2),F(1)):
  x=z(k,t);y0=z(l,F(0));y1=z(l,F(1))
  B={F(0),F(-1)}
  for r in roots:
   a=det(x,y0,r);b=det(x,y1,r)-a
   if b:B.add(-a/b)
  Q=sorted(B);U=[Q[0]-1,Q[-1]+1,*Q,*[(a+b)/2 for a,b in zip(Q,Q[1:])]]
  for u in U:
   if u in (0,-1):continue
   y=z(l,u)
   for g,h in product((1,-1),repeat=2):
    a=tuple(g*w for w in x);b=tuple(h*w for w in y)
    # all determinants involving two roots and one selected free, plus all
    # determinants with both free. The final flags preserve antipodal pairs.
    s=tuple(sgn(det(a,r,v))for r,v in combinations(roots,2))+tuple(sgn(det(b,r,v))for r,v in combinations(roots,2))+tuple(sgn(det(a,b,r))for r in roots)+(sgn(dot(a,b))if not any(cross(a,b))else 0,)
    SS.setdefault(s,(*ioint(a),*ioint(b)))
 return SS
B=set()
for k in range(4):
 for l in range(k,4):
  S=samples4(k,l);B.update(S.values())
  print('free positions',k,l,'complete sign patterns',len(S),flush=True)
print('total exact two-free representative vectors',len(B),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_four_two_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-std=c++17',P/'t10_generic_2dense_2pair_stage1.cpp','-o',exe],check=True)
 with(P/'t10_generic_2dense_2pair_stage1_candidates.dat').open('w')as f:
  subprocess.run([exe],input='\n'.join(' '.join(map(str,x))for x in sorted(B))+'\n',stdout=f,text=True,check=True)
 for l in (P/'t10_generic_2dense_2pair_stage1_candidates.dat').open():
  if not l.startswith('C '):print(l.strip(),flush=True)
