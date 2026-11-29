"""Build native nonnegative unit-star cover for each residue k mod lcm(1..n), with both first axes tight."""
import sys,json
from pathlib import Path
import numpy as np
from math import gcd,lcm,comb
from fractions import Fraction as F
from two_tight_small import Check
from star_cover_witness import zeta,solve_mod,superset_inv
R=Path(__file__).parent/'certificate_examples'
def build(n,u):
 raw=json.loads((R/('two_tight_signed_n%d_u%d.json'%(n,u))).read_text());L=raw['L'];N=1<<n;T=np.array([v.bit_count()for v in range(N)],dtype='int64');M=np.arange(N,dtype='int64');X=np.stack([(M>>i)&1 for i in range(n)],axis=1)
 C=Check(n,u,True);fs=C.fs;Z=zeta((X@np.array(fs).T==1).astype('int64'),-1) if fs else np.zeros((N,0),dtype='int64');orders=np.array([lcm(*(int(v)//gcd(int(v),int(x)) for x,v in zip(z[1:],T[1:]))) for z in Z.T]);Q=[s*comb(n,s)for s in range(1,n+1)];q=np.array([0]+[L//Q[t-1]for t in T[1:]],dtype='int64')
 H=sum(F(1,i)for i in range(1,n+1));bur=[];U=[tuple((a>>i)&1 for i in range(n))for a in range(1,N)]+fs
 for case in raw['residues']:
  k=case['k'];Y=np.array([0]+[k]*(N-1),dtype='int64')
  for s,e in case['excess'].items():Y[int(s)]+=e
  MO=zeta(Y,-1);x=np.zeros(len(fs),dtype='int64');l=1
  for p,pwr,ids,fac,A in C.ps:
   b=MO[ids]*fac%pwr;z=solve_mod(A,b,p,pwr);x+=l*((z-x)*pow(l,-1,pwr)%pwr);l*=pwr
  assert l==L
  if len(x):x%=orders
  y=MO-Z@x;assert np.all(y[1:]%T[1:]==0);y[1:]=(y[1:]//T[1:])*np.where(T[1:]%2,1,-1)
  xx=np.array(superset_inv(y),dtype='int64');ss=max([0]+[-(int(v)//int(b))for v,b in zip(xx[1:],q[1:])]);xx+=ss*q
  K=k+ss*L;coeff=[int(i)for i in xx[1:]]+[int(i)for i in x];assert min(coeff)>=0
  m=int(K*H+F(case['weighted_excess_numerator'],L));assert sum(coeff)==m
  bur.append(dict(k=K,m=m,excess=case['excess'],mult={str(a):h for a,h in enumerate(coeff) if h}))
 out=dict(n=n,u=u,L=L,normals=U,cases=bur)
 (R/('two_tight_native_n%d.json'%n)).write_text(json.dumps(out,separators=(',',':'))+'\n')
 print(n,len(bur),'cases, unit-one-star verified, uniform bound k>=',max(c['k']for c in bur)-L+1,flush=True)
if __name__=='__main__':
 for n in range(3,7):build(n,2)
