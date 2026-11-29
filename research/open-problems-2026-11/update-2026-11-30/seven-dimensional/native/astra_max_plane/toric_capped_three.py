from itertools import combinations_with_replacement,product
from math import comb
from fractions import Fraction
import sys
from sympy.polys.matrices import DomainMatrix
from sympy import Matrix

def capA(k):
 # 2u,2v,2w sorted. Either all even or all odd, <=k, sum<=2k.
 return [x for x in combinations_with_replacement(range(k+1),3) if len(set(i%2 for i in x))==1 and sum(x)<=2*k]
def run(k):
 D=(11*k+5)//6;goal=3*k-D;A=capA(k);Rs=[]
 for d in range(max(0,goal-1),goal+1):
  ex=[(i,j,h) for h in range(d//3+1) for j in range((d-3*h)//2+1) for i in range(d-3*h-2*j+1)];V=[]
  for v in A:
   w=(sum(v),sum(v[i]*v[j] for i in range(3) for j in range(i)),v[0]*v[1]*v[2]);V.append([w[0]**i*w[1]**j*w[2]**h for i,j,h in ex]);
  dm=lambda z:DomainMatrix.from_Matrix(Matrix(z));r0=dm(V[1:]).rank();r=dm(V).rank();Rs.append((d,r,r0));
 print('k',k,'target D',D,'A orbits',len(A),'dual d,rank,redrank',Rs,'D achieved?',Rs[0][1]==Rs[0][2],flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):run(k)
