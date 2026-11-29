from verify_odd_smith import *
from fractions import Fraction as F
from itertools import combinations
import math
def positive_matrix(q):
 Z=np.array([[1-2*(m>>j&1)for j in range(q)]for m in range(2**(q-1))],dtype=np.int16);r=q//2;C=np.array([Z[:,i]!=Z[:,j] for i,j in combinations(range(q),2)],dtype=np.int16).T
 eta=np.array([z for z in Z if (sum(z<0)%2)==(r%2) and sum(z)!=0],dtype=np.int16);A=np.column_stack((C,Z@eta.T==0));assert not A[0].any();A[0,:]=1;return A
def verify(q):
 r=q//2;M=2**(q-2);E=list(combinations(range(q),2));B=matrix(q,q);Z=np.array([[1-2*(m>>j&1)for j in range(q)]for m in range(2**(q-1))],dtype=np.int64);et=np.array([a for a in Z if (sum(a<0)%2)==((r+1)%2)]);assert len(et)==M
 # q=8: explicit both prime character perturbations 1/5 and 1/3; alpha=3/4 gives core denominator four.
 assert q==8;h=comb(q,r)//2;den=60;xx=3*(den//4)+den+et[:,0]*et[:,1]*(den//5)+et[:,:4].prod(axis=1)*(den//3);yy=[den//4]*len(E);coeff=np.r_[yy,xx];data=B@coeff;assert np.all(data%den==0)and min(coeff)>0 and math.gcd(den,*map(int,coeff))==1
 print('q=8 one full demand, grade',data[0]//den,'min positive-cover dilation',den,'all point entries range',int(min(data[1:])//den),int(max(data[1:])//den))
 for N in [8,9,10]:
  m=matrix(q,N);vv=local(m,2,8);print('actual negative q=8 N=',N,'complete 2-adic valuations',dict(vv));assert max(vv)==2
 for p in (2,3,5):print('actual positive q=8 p=',p,'complete local valuations',dict(local(positive_matrix(q),p,7)))
 for r in (4,8,16):
  ks=elems(r);hh=comb(2*r,r)//2;assert all(k%2 for k,_ in ks)and hh%2;print('negative q=',2*r,'complete worst dilation',4*lcm(*(k for k,b in ks)))
 print('PASS complete-multiplier planted example and actual finite matrix diagnostics.')
if __name__=='__main__':verify(8)
