from math import comb,prod,lcm
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from itertools import combinations
import sys

def mat(n,U):
 D=(1<<n)-1;A=[[t.bit_count() if t==s else 0 for s in range(1,D+1)]for t in range(1,D+1)]
 for a in range(1,D+1):
  for j in range(U,n):
   if not(a>>j&1):continue
   for h in range(2,a.bit_count()):
    for t,row in enumerate(A,1):
     s=t.bit_count();row.append(((-1)**(s-1))*((-1)**h*(comb(s-1,h) if s-1>=h else 0)-1)if t>>j&1 and t&a==t else 0)
 return Matrix(A)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  base=prod(i.bit_count() for i in range(1,1<<n));print('n',n,flush=True)
  for u in range(min(4,n)+1):
   A=mat(n,u);H=hermite_normal_form(A,D=base);idx=prod(H[i,i]for i in range(H.rows));print('good',u,'index',idx,'ratio to full',idx//lcm(*range(1,n+1)),flush=True)
