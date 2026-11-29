"""Original F1009 Hasse coordinate ranks versus a whitened, white-only dual.
Nonparallel split complete intersections, arbitrary holes, and all degrees in
a band. Local inverse reversion is done from the literal defining factors.
"""
import math,random,itertools,numpy as np
from verify_guardo_first_jumps import rowrank,basis,P as p
from verify_guardo_multipuncture import evalblock
rng=random.Random(451938)
def inv(A):
 n=len(A);a=np.concatenate([np.array(A,dtype='int64')%p,np.eye(n,dtype='int64')],axis=1)
 for i in range(n):
  v=np.flatnonzero(a[i:,i])
  if not len(v):return None
  j=i+int(v[0]);a[[i,j]]=a[[j,i]];a[i]=a[i]*pow(int(a[i,i]),-1,p)%p
  t=a[:,i].copy();t[i]=0;a=(a-t[:,None]*a[i])%p
 return a[:,n:]
def sample(axes):
 n=len(axes)
 while True:
  fs=[[np.array([rng.randrange(p) for _ in range(n+1)],dtype='int64') for j in range(a)] for a in axes];pts=[]
  for S in itertools.product(*fs):
   h=np.array(S);A=inv(h[:,:n]);
   if A is None:break
   P=tuple(int(x) for x in (-A@h[:,n]%p));pts.append(P)
  else:
   if len(pts)==len(set(pts)):return fs,pts
class Ring:
 def __init__(self,n,m):
  self.n=n;self.m=m;self.sh=basis(n,m-1);self.ix={v:i for i,v in enumerate(self.sh)};self.N=len(self.sh);self.one=self.const(1);self.units=[self.mono(tuple(int(i==j) for i in range(n))) for j in range(n)] if m>1 else None
  self.muldata=[([self.ix[t] for t in itertools.product(*(range(j+1) for j in s))],[self.ix[tuple(si-ti for si,ti in zip(s,t))] for t in itertools.product(*(range(j+1) for j in s))]) for s in self.sh]
 def const(self,a):
  v=np.zeros(len(self.sh),dtype='int64');v[0]=a;return v
 def mono(self,e):
  v=self.const(0);v[self.ix[e]]=1;return v
 def mul(self,a,b):return np.array([a[i]@b[j]%p for i,j in self.muldata],dtype='int64')
 def lin(self,x,l):
  return (sum(z*q for z,q in zip(x,l[:-1]))+self.const(l[-1]))%p
 def prod(self,li):
  a=self.one
  for v in li:a=self.mul(a,v)
  return a
 def vals(self,fs,x):
  return [self.prod([self.lin(x,l) for l in lines]) for lines in fs]
 def inverse(self,fs,P):
  n=self.n;b=self.m
  x=[self.const(v) for v in P];J=np.zeros((n,n),dtype='int64')
  for i,ls in enumerate(fs):
   vs=np.array([int(l@np.array(P+(1,)))%p for l in ls]);assert np.sum(vs==0)==1
   j=int(np.flatnonzero(vs==0)[0]);vf=1
   for z in vs[vs!=0]:vf=vf*int(z)%p
   J[i]=ls[j][:n]*vf%p
  Ji=inv(J);assert Ji is not None
  for k in range(1,b):
   defect=np.array([(v-u)%p for v,u in zip(self.vals(fs,x),self.units)]);ix=[i for i,s in enumerate(self.sh) if sum(s)==k];cor=(-Ji@defect[:,ix])%p
   for j in range(n):x[j][ix]=cor[j]
  if b>1:assert all(np.array_equal(v,u) for v,u in zip(self.vals(fs,x),self.units))
  return x
 def cachemon(self,xx,maxd):
  tab={tuple([0]*len(xx)):self.one}
  for e in basis(self.n,maxd)[1:]:
   i=next(i for i in range(len(e)) if e[i]);q=list(e);q[i]-=1;tab[e]=self.mul(tab[tuple(q)],xx[i])
  return tab
 def rows(self,axes,D,tables):
  n=self.n;k=self.m;sig=sum(axes)-n;M=self.N;rows=[]
  for b in self.sh:
   if sum(b)!=k-1:continue
   lim=sig-1+sum(i*j for i,j in zip(b,axes))-D
   if lim<0:continue
   ks=np.array([self.ix.get(tuple(bi-gi for bi,gi in zip(b,g)),M) for g in self.sh]);qs=basis(n,lim)
   for q in qs:rows.append(np.concatenate([np.r_[tab[q],0][ks] for tab in tables]))
  return np.array(rows,dtype='int32').reshape(-1,M*len(tables))
def run(axes,mmax):
 n=len(axes);fs,pts=sample(axes);perm=rng.sample(list(range(len(pts))),len(pts));counts=[1,min(3,len(pts)-1),min(5,len(pts)-1),len(pts)];tests=0
 for m in range(1,mmax+1):
  r=Ring(n,m);sig=sum(axes)-n;maxd=sig-1+max(axes)*(m-1)
  tabs=[r.cachemon(r.inverse(fs,P),maxd) for P in pts]
  for D in range(0,maxd+3):
   E=[evalblock(n,D,m,P) for P in pts];ra=rowrank(np.vstack(E))
   for w in sorted(set(counts)):
    T=perm[:w];red=perm[w:];expected=ra-(rowrank(np.vstack([E[j] for j in red])) if red else 0)
    # Dual function does not receive any red point, red block or defining factor.
    A=r.rows(axes,D,[tabs[i] for i in T]);got=w*r.N-rowrank(A)
    assert got==expected,(axes,m,D,w,got,expected);tests+=1
  print('axes',axes,'m',m,'white sizes',counts,'total raw dual comparisons so far',tests,flush=True)
 return tests
if __name__=='__main__':
 tests=sum(run(axes,m) for axes,m in [((2,3),4),((3,3),3),((3,4),3),((2,2,2),3),((2,2,3),3)])
 print('PASS',tests,'white-only dual vs native red/white Hasse ranks, prime',p,flush=True)
