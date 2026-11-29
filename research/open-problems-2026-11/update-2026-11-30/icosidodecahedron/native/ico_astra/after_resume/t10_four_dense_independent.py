"""Independent rational cell solver and strictly positive RREF circuit audit."""
from itertools import combinations,product
from fractions import Fraction as Q
from collections import Counter
from math import isqrt
G2=list(combinations(range(10),2));G3=list(combinations(range(10),3));J={k:list(combinations(range(10),k))for k in (2,3,4)}
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def roots(t):
 a,b,c=t
 if c:
  z=b*b-4*a*c
  if z<0:return ()
  r=isqrt(z);assert r*r==z,t
  return Q(-b+r,2*c),Q(-b-r,2*c)
 return (Q(-a,b),) if b else ()
def product2(A,B):
 a,b=A;c,d=B;return (a*c,b*c+a*d,b*d)
def sub(A,B):return tuple(a-b for a,b in zip(A,B))
def sample(Z,pos=False):
 Z=sorted(set(Z))
 if pos:
  assert not Z or Z[0]>0
  return [Q(1)]if not Z else [*Z,Z[-1]+1,*[(a+b)/2 for a,b in zip([Q(0),*Z],Z)]]
 return [*Z,Z[0]-1,Z[-1]+1,*[(a+b)/2 for a,b in zip(Z,Z[1:])]]
def sign(x):return (x>0)-(x<0)
def pos(U,Z):
 V=[list(v)for v in zip(*(U[i]for i in Z))];m=len(Z);j=0;p=[]
 for h in range(m):
  a=next((i for i in range(j,3)if V[i][h]),None)
  if a is None:continue
  V[a],V[j]=V[j],V[a];b=V[j][h];V[j]=[Q(x,b)if isinstance(x,int) and isinstance(b,int) else x/b for x in V[j]]
  for t in range(3):
   if t==j or not V[t][h]:continue
   z=V[t][h];V[t]=[x-z*y for x,y in zip(V[t],V[j])]
  p.append(h);j+=1
  if j==3:break
 if j+1!=m:return False
 f=next(i for i in range(m)if i not in p)
 return all(V[j][f]<0 for j in range(m-1))
def good(U):
 for i,j in G2:
  a=cross(U[i],U[j]);
  if not any(a):continue
  Z=[sign(dot(a,u))for u in U]
  if min(Z.count(-1),Z.count(1))<2 or Z.count(0)>5:return False
 return True
def counts(U,F):
 if not good(U):return None
 C={i:[z for z in T if pos(U,z)]for i,T in J.items()};short=C[2]+C[3]
 A=tuple(sum(set(z)<=w for z in short)for w in F)
 if min(A)<3:return None
 return sum(map(len,C.values())),len(short),len(C[2]),A

def concurrent():
 C=Counter();D=Counter();crit=set()
 Zbase=[(1,0),(0,1),(1,1)]
 for stay,reste in [((2,2,1),0),((2,2,0),1),((2,1,1),1)]:
  for within in product(*(tuple(combinations((0,1),a))for a in stay)):
   fix=[Q(z)for z in (1,1,-1)]
   slots=[(0,0),(0,0),(0,0)]; on=[];off=[]
   for o,(a,b) in zip(within,Zbase):
    for j,v in enumerate((1,-1)):
     r=len(slots);(on if j in o else off).append(r);slots.append((v*a,v*b))
   (on if reste else off).append(9)
   assert len(on)==5 and len(off)==2
   for e,f,g in product((1,-1),repeat=3):
    def make(s,r):
     P=[(*v,Q(fix[i] if i<3 else 0))for i,v in enumerate(slots)]+[(e,e*s,Q(0))]
     for j,z in zip(off,(f,g*r)):P[j]=(*P[j][:2],Q(z))
     return P
    def T(s,r):
     U=make(s,r);return [dot(cross(U[i],U[j]),U[k])for i,j,k in G3]
    a00,a10,a01,a11=(T(*i)for i in ((0,0),(1,0),(0,1),(1,1)))
    XX=set()
    for a,b,c,d in zip(a00,a10,a01,a11):
     P0=(a,b-a);R0=(c-a,d-c-b+a)
     assert all(x.denominator==1 for x in (*P0,*R0));XX.add(tuple(map(int,(*P0,*R0))))
    S={Q(0),Q(1)}
    for a,b,c,d in XX:S.update(roots((a,b,0)));S.update(roots((c,d,0)))
    for (a,b,c,d),(e0,f0,g0,h0) in combinations(XX,2):S.update(roots(sub(product2((a,b),(g0,h0)),product2((e0,f0),(c,d)))))
    crit.update(S)
    F=[set((0,1,2,3+2*i,4+2*i))for i in range(3)]+[set(on)];V=set()
    for s in sample(S):
     if s in (0,1):continue
     V0=[(a+b*s,c+d*s)for a,b,c,d in XX];R={-x/y for x,y in V0 if y and x*y<0}
     for r in sample(R,True):
      L=tuple(sign(x)for x in T(s,r))
      if L in V:continue
      V.add(L);C['sectors']+=1
      v=counts(make(s,r),F)
      if v is not None:D[v]+=1
 print('independent concurrent sectors',C,'rational breakpoint set',sorted(crit),'all dense',sum(D.values()),'by N',dict(Counter({n:sum(v for (p,*_),v in D.items()if p==n)for n,*_ in D})))
 assert sum(C.values())==480 and sum(D.values())==320 and max(k[0]for k in D)==17

def uniform():
 V=range(4);E=list(combinations(V,2));m=[1 if e in ((0,1),(2,3))else 2 for e in E];q=Counter();D=Counter()
 for z in product(*(range(k+1)for k in m)):
  U=[];I=[]
  for (a,b),n,k in zip(E,m,z):
   A=tuple((i==a)-(i==b)for i in range(3)); U+=([A]*k+[tuple(-x for x in A)]*(n-k));I+=[(a,b)]*n
  F=[{j for j,e in enumerate(I)if i not in e}for i in V]
  if not good(U):continue
  q['two sided']+=1;c=counts(U,F)
  if c is not None:D[c]+=1
 print('independent uniform',dict(q),'all dense',sum(D.values()),'distribution',dict(D))
 assert q['two sided']==48 and sum(D.values())==16 and max(k[0]for k in D)==14
if __name__=='__main__':uniform();concurrent();print('PASS four dense residual kernels impossible when N>=19')
