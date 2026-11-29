from fractions import Fraction as F
from collections import Counter
from math import lcm,gcd,factorial,comb,prod
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def parts(n,m=999):
 if n==0:yield ();return
 for j in range(1,min(n,m)+1):
  for z in parts(n-j,j):yield (j,)+z
def invariants(n):
 N=n+1;v=[]
 for b in parts(n-1):
  c=[1-z for z in b]+[1]*(N-len(b));h=Counter(c);M=factorial(N)//prod(factorial(s)for s in h.values());dp={(0,0):1}
  for a,t in h.items():
   tmp={}
   for (s,w),z in dp.items():
    for j in range(min(t,N//2-s)+1):key=(s+j,w+j*a);tmp[key]=tmp.get(key,0)+z*comb(t,j)
   dp=tmp
  z=[M*dp.get((s,1),0)//comb(N,s)for s in range(1,N//2+1)];assert all((M*dp.get((s,1),0))%comb(N,s)==0 for s in range(1,N//2+1));v.append(z)
 L=lcm(*range(1,n+1));H=sum(F(1,s)for s in range(1,n+1));mult=N//gcd(N,2);basic=mult//gcd(int(L*H),mult)
 A=Matrix(v).T;B=hermite_normal_form(A);x=B.inv()*Matrix([1]*B.rows);k=lcm(*(int(z.q)for z in x));return n,N,L,k//L,basic,len(v)
if __name__=='__main__':
 import sys
 for n in range(2,int(sys.argv[1])+1):print(invariants(n),flush=True)
