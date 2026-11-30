"""Complete exact all three single-kernel real directions when 7 roots remain,
for four generic actual failure kernels in t10,s3 with 3 dense + singleton."""
from itertools import combinations,combinations_with_replacement,product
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
def points(b,n=1):
 q=sorted(set(b));z=list(q)
 z.extend(q[0]-i for i in range(1,n+1));z.extend(q[-1]+i for i in range(1,n+1))
 z.extend(a+(b-a)*F(i,n+1)for a,b in zip(q,q[1:])for i in range(1,n+1))
 return sorted(set(z))
def attach(SS,X):
 for si in product((1,-1),repeat=3):
  D=tuple(tuple(s*a for a in x)for s,x in zip(si,X));S=list(roots)+list(D)
  # exact signed chirotope; preserve antipodal pairs even on walls.
  z=tuple(sgn(det(*p))for p in combinations(S,3))+(tuple(sgn(dot(a,b))if not any(cross(a,b))else 0 for a,b in combinations(D,2)))
  SS.setdefault(z,tuple(y for x in D for y in ioint(x)))
def board(a,b,c):
 if a==c:
  S=points([F(0),F(-1)],3)
  return (tuple(z(a,q)for q in t)for t in combinations_with_replacement([x for x in S if x not in (0,-1)],3))
 if a==b or b==c:
  # a duplicated kernel gets two ordered/equal free parameters. Anchor the singleton.
  g=a if a==b else b;h=c if a==b else a
  S=[]
  for v in (F(-2),F(-1,2),F(1)):
   y=z(h,v);x0=z(g,F(0));x1=z(g,F(1));Q={F(0),F(-1)}
   for r in roots:
    u=det(x0,y,r);w=det(x1,y,r)-u
    if w:Q.add(-u/w)
   for s,t in combinations_with_replacement([x for x in points(Q,2)if x not in (0,-1)],2):
    x,v=z(g,s),z(g,t);S.append((x,v,y)if a==b else(y,x,v))
  return iter(S)
 # All free points in three different kernels. Use barycentric triangle
 # section at common fourth coordinate -1. At infinity tests are A+B=1,
 # B+C=1, C+A=1; finite root tests depend only on single endpoints 0/1.
 S=[];d,=set(range(4))-{a,b,c}
 for A in (F(-1),F(1,4),F(1,2),F(3,4),F(2)):
  for B in points([F(0),F(1),A,1-A]):
   if B in (0,1):continue
   L=[F(0),F(1),1-A,1-B]
   if A+B!=1:L.append((1-A)*(1-B)/(1-A-B))
   for C in points(L):
    if C in (0,1):continue
    x=[0]*4;y=[0]*4;w=[0]*4
    x[b],x[c],x[d]=A,1-A,-1
    y[a],y[c],y[d]=1-B,B,-1
    w[a],w[b],w[d]=C,1-C,-1
    S.append((x[:3],y[:3],w[:3]))
 return iter(S)
B=set()
for a,b,c in combinations_with_replacement(range(4),3):
 Q={}
 for X in board(a,b,c):attach(Q,X)
 B.update(Q.values())
 print('all oriented sign cells 7 roots, free kernel tuple',a,b,c,len(Q),flush=True)
print('global representatives',len(B),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_four_three_')as d:
 exe=Path(d)/'go'
 subprocess.run(['g++','-O3','-std=c++17',P/'t10_generic_2dense_2pair_stage3.cpp','-o',exe],check=True)
 with(P/'t10_generic_2dense_2pair_stage3_candidates.dat').open('w')as w:
  subprocess.run([exe],input='\n'.join(' '.join(map(str,v))for v in sorted(B))+'\n',text=True,stdout=w,check=True)
 for l in (P/'t10_generic_2dense_2pair_stage3_candidates.dat').open():
  if not l.startswith('C '):print(l.strip(),flush=True)
