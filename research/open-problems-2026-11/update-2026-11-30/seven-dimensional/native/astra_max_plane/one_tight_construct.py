"""Exact one-prescribed-binary-axis certificates for the sharp tiny-slack residue classes.
Prime-block elimination only finds the coefficients. The output verifier uses raw dot products, all vertices.
"""
import sys,itertools,json,random
from pathlib import Path
from fractions import Fraction as F
from math import gcd,lcm,comb,prod
import numpy as np
from star_cover_witness import zeta,solve_mod,profile,superset_inv

def arithmetic(n):
 H=sum((F(1,j)for j in range(1,n+1)),F(0));d=H.denominator;A=H.numerator;a=d&-d
 g,s=max((gcd(d,s*comb(n,s)),s) for s in range(1,n+1) if (gcd(d,s*comb(n,s))&-gcd(d,s*comb(n,s)))==a);k=(-d//g*pow(A,-1,d))%d;assert k%2 and F(k)*H+F(1,g)==-((-k*H).numerator//H.denominator);return H,d,g,s,k

def verify(w):
 n,k,E=w['n'],w['k'],w['excess_mask'];G=w['G'];H=sum(F(1,j)for j in range(1,n+1));q=E.bit_count()*comb(n,E.bit_count());pts=list(range(1,1<<n));rows=[0]*(1<<n);d=[0]*n;size=0
 for f in w['planes']:
  v=f['normal'];c=f['mult'];assert isinstance(c,int) and c>0 and v[0]in (0,1) and sum(z not in(0,1)for z in v)<=1;size+=c
  for i in range(n):d[i]+=c*(v[i]!=0)
  for s in pts:rows[s]+=c*(sum(v[i]for i in range(n)if s>>i&1)==1)
 assert all(rows[s]==k+(q//G if s==E else 0)for s in pts)and size==k*H+F(1,G)and d[0]==k and min(d[1:])>k
 assert G>n*(n-1) and q%G==0 and min(rows[1:])==k and w['size']==size;return d

def build(n,tries):
 H,d,G,s,r=arithmetic(n);N=1<<n;L=lcm(*range(1,n+1));t=np.array([a.bit_count()for a in range(N)],dtype=np.int64);Q=s*comb(n,s);cols=[w for w in profile(n)if w[1]!=0];orders=np.array([lcm(*range(1,v[2]+1))for v in cols],dtype=np.int64);M=np.arange(N,dtype=np.int64);A=np.stack([zeta((t[M&a]-h*((M>>i)&1)==1).astype(np.int64),-1)for a,i,h in cols],axis=1);basis=np.array([0]+[L//(j.bit_count()*comb(n,j.bit_count()))for j in range(1,N)],dtype=np.int64)
 primes=[]
 for p in range(2,n+1):
  if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  ids=np.flatnonzero((t!=0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);primes.append((p,m,ids,fac,(A[ids]*fac[:,None])%m))
 best=None
 for attempt in range(tries):
  rng=random.Random(731201+attempt);E=sum(1<<i for i in ([*range(s)] if attempt%2==0 else [*range(1,s+1)]));k=r+d*(attempt//2%(L//d));y=np.array([0]+[k+int(v==E)*(Q//G)for v in range(1,N)],dtype=np.int64);Y=zeta(y,-1);x=np.zeros(len(cols),dtype=np.int64);l=1
  jj=list(range(len(cols)));rng.shuffle(jj)
  if attempt%3!=2:jj.sort(key=lambda i:cols[i][2]);jj=np.array(jj,dtype=np.int64)
  for p,m,ids,fac,AA in primes:
   B=Y[ids]*fac%m;z=np.empty(len(cols),dtype=np.int64);z[jj]=solve_mod(AA[:,jj],B,p,m);assert not np.any((AA@z-B)%m);x+=l*((z-x)*pow(l,-1,m)%m);l*=m
  assert l==L;x%=orders;R=Y-A@x
  assert np.all(R[1:]%t[1:]==0);R[1:]=(R[1:]//t[1:])*np.where(t[1:]%2,1,-1);binx=np.array(superset_inv(R),dtype=np.int64);j=max(0,max(-(int(v)//int(b)) for v,b in zip(binx[1:],basis[1:])));K=k+j*L
  if best is not None and K>=best:continue
  binx+=j*basis;assert min(binx[1:])>=0;planes=[{'normal':[int(a>>i&1)for i in range(n)],'mult':int(binx[a])}for a in range(1,N)if binx[a]]+ [{'normal':[int((a>>t)&1)-h*int(t==i)for t in range(n)],'mult':int(c)}for(a,i,h),c in zip(cols,x)if c];w=dict(n=n,k=K,size=int(K*H+F(1,G)),G=G,excess_mask=E,protected_index=0,planes=planes);d_i=verify(w);best=K;out=Path(__file__).parent/'certificate_examples'/('one_tight_raw_n%d.json'%n);out.write_text(json.dumps(w,separators=(',',':'))+'\n');print('n',n,'attempt',attempt,'k',K,'m',w['size'],'G',G,'axes',d_i,'nneg',int(np.sum(x)),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--verify':
  for f in sys.argv[2:]:w=json.loads(Path(f).read_text());print(w['n'],w['k'],w['size'],'valid all',2**w['n']-1,'vertices, axis costs',verify(w))
 else:build(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 12)
