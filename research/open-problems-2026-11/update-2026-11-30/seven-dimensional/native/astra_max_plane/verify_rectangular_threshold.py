"""Independent, exact rational rank of native Cartesian Hasse jets. Directly
constructs monomial matrices: does not use the white-response equations of the proof."""
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from math import comb
import time
def raw(X,Y,k,D):
 mon=[(i,n-i)for n in range(D+1)for i in range(n+1)]
 M=[]
 for x in X:
  for y in Y:
   if x==y==0:continue
   for d in range(k):
    for a in range(d+1):
     b=d-a;M.append([comb(i,a)*comb(j,b)*x**(i-a)*y**(j-b)if i>=a and j>=b else 0 for i,j in mon])
 A=DM.from_list(M,s.ZZ);w=DM.from_list([[int(i+j==0)for i,j in mon]],s.ZZ);r=A.rank();rw=A.vstack(w).rank()
 return r,rw
def verify(X,Y,k,pred):
 t=time.monotonic()
 for D,should in [(pred-1,False),(pred,True)]:
  r,rw=raw(X,Y,k,D);assert (rw>r)==should,(X,Y,k,D,r,rw)
 print(X,Y,'k',k,'minimum',pred,'seconds',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
 for S,T in [([0,1],[0,1]),([0,1,2],[0,1,2]),([0,1,2],[0,1,3])]:
  N=len(S)-1
  verify(S,T,3,4*N+1)
  verify(S,T,4,5*N+1+int(S!=T))
 verify([0,1,2],[0,-1,1],3,9)
 verify([0,-1,1],[0,-2,2],3,8)
 print('exact original Q-ranks: PASS')
