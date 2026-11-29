from math import comb, gcd,lcm,prod
from fractions import Fraction as F
import itertools,numpy as np
from star_cover_witness import zeta, solve_mod
def cols(n,u):
 for breaks in itertools.combinations(range(2*n-1),n):
  B=[-1]+list(breaks)+[2*n-1];b=[B[i+1]-B[i]-1 for i in range(n+1)];assert sum(b)==n-1
  c=tuple(1-x for x in b[:n])
  if all(x in (0,1)for x in c[:u]) and min(c)<0:yield c
class Check:
 def __init__(self,n,u,stars=False):
  N=1<<n;t=np.array([S.bit_count()for S in range(N)],dtype='int64');M=np.arange(N,dtype='int64');self.fs=[c for c in cols(n,u) if not stars or sum(x<0 for x in c)<=1];X=np.stack([(M>>i)&1 for i in range(n)],axis=1)
  Z=zeta((X@np.array(self.fs).T==1).astype('int64'),-1) if self.fs else np.zeros((N,0),dtype='int64')
  self.ps=[]
  for p in range(2,n+1):
   if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
   m=p
   while p*m<=n:m*=p
   ids=np.flatnonzero((t>0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);AA=Z[ids]*fac[:,None]%m
   self.ps.append((p,m,ids,fac,AA))
 def fail(self,y):
  Y=zeta(np.array(y,dtype='int64'),-1)
  for p,m,ids,fac,A in self.ps:
   try:z=solve_mod(A,Y[ids]*fac%m,p,m)
   except AssertionError:return m
  return None
def reps(n,u,s):
 for r in range(min(s,u)+1):
  if 0<=s-r<=n-u:yield (1<<r)-1+(((1<<(s-r))-1)<<u)
def test():
 for n,k in [(4,1),(5,21),(6,11),(6,31),(6,51)]:
  if n not in (5,6):continue
  tool=Check(n,2);print('n',n,'k',k,'nonbinary-unit-cols',len(tool.fs))
  base=[0]+[k]*((1<<n)-1);base[3]+=1
  for E in ([0]if n==5 else [v for s in [3,4]for v in reps(n,2,s)]):
   c=base[:]
   if E:c[E]+=1
   print('  e+',(E,E.bit_count(),(E&3).bit_count()),'bad prime power',tool.fail(c))
if __name__=='__main__':test()
