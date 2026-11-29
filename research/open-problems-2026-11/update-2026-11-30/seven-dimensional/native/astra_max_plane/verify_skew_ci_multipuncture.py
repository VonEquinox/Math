"""Hasse ranks on genuinely nonCartesian intersections of split plane/P3 hypersurfaces.
No CI local parameters, no assumed axis alignment and no transformation from a rectangular grid.
Each degree class is an independent family of random rational affine hyperplanes;
all cross intersections must be finite, distinct and have nonsingular original normals mod p.
"""
import math,itertools,random,numpy as np
from functools import lru_cache
R=random.Random(611223)
def rr(A,p):
 A=np.asarray(A,dtype=np.int64).copy()%p;k=0
 if not len(A):return 0
 for j in range(A.shape[1]):
  v=np.flatnonzero(A[k:,j])
  if not len(v):continue
  h=k+int(v[0]);A[[k,h]]=A[[h,k]];t=(A[k,j:]*pow(int(A[k,j]),-1,p))%p
  ids=np.flatnonzero(A[k+1:,j])+k+1
  if len(ids):A[ids,j:]=(A[ids,j:] - A[ids,j,None]*t)%p
  k+=1
  if k==len(A):break
 return k
def xsolve(cols,p):
 a=np.array(cols,dtype='int64')%p;d=len(a)
 for j in range(d):
  v=np.flatnonzero(a[j:,j])
  if not len(v):return None
  k=j+int(v[0]);a[[j,k]]=a[[k,j]];a[j]=a[j]*pow(int(a[j,j]),-1,p)%p
  for i in range(d):
   if i!=j:a[i]=(a[i]-a[i,j]*a[j])%p
 return tuple(a[:,-1])
def build(axis,p):
 n=len(axis)
 for attempt in range(40000):
  fam=[[tuple(R.randrange(1,p) for _ in range(n+1)) for _ in range(m)] for m in axis]
  pts=[xsolve(C,p) for C in itertools.product(*fam)]
  if None not in pts and len(set(pts))==len(pts):return pts
 raise Exception('could not construct generic hyperplane families')
@lru_cache(None)
def mons(n,d):return tuple(t for t in itertools.product(range(d+1),repeat=n) if sum(t)<=d) if d>=0 else ()
def raw(x,m,d,p):
 n=len(x);mon=np.array(mons(n,d));basic=mons(n,m-1);N=len(mon);r=[]
 b=[np.array([[math.comb(k,l)*pow(int(a),k-l,p)%p if k>=l else 0 for k in range(d+1)] for l in range(m)]) for a in x]
 for e in basic:
  v=np.ones(N,dtype='int64')
  for j in range(n):v=v*b[j][e[j],mon[:,j]]%p
  r.append(v)
 return np.array(r)
checks=0
for ax,p in [((2,5),13),((2,6),17),((3,6),23),((2,2,5),29),((2,3,6),47)]:
 X=build(ax,p);N=len(X);n=len(ax);sig=sum(i-1 for i in ax);g=max(ax)-min(ax)
 @lru_cache(None)
 def ev(m,d):return [raw(x,m,d,p) for x in X]
 @lru_cache(None)
 def full(m,d):return rr(np.vstack(ev(m,d)),p)
 for t in range(1,g+1):
  for T in {tuple(range(t)),tuple(sorted(R.sample(range(N),t)))}:
   def hf(j):return rr(np.vstack([ev(1,j)[i] for i in T]),p) if j>=0 else 0
   rho=next(j for j in range(t) if hf(j)==t)
   for m in range(1,4):
    if (n,m)==(3,3) and ax==(2,3,6):continue
    D=(m-1)*min(ax)+sig-rho
    def v(d):return full(m,d)-rr(np.vstack([x for i,x in enumerate(ev(m,d)) if i not in T]),p)
    assert v(D-1)==0 and v(D)>0;(checks:=checks+2)
    for d in range(D,D+g-rho-1):
     pred=sum(t-hf(sig-1-(d-sum(a*i for a,i in zip(ax,h)))) for h in mons(n,m-1) if sum(h)==m-1)
     assert v(d)==pred,(ax,p,t,T,m,d,v(d),pred)
     checks+=1
 print('PASS nonparallel CI',ax,'char',p,'cumulative',checks,flush=True)
print('PASS',checks,'non-Cartesian joint Hasse tests')
