"""Direct local Smith elimination on 0/1 augmented-cover columns, independently of harmonic proof."""
from itertools import combinations
from math import comb,lcm
import numpy as np,sys,collections
def v(a,p):
 i=0
 while a%p==0:a//=p;i+=1
 return i
def matrix(q,N):
 n=2**(N-1);r=q//2;xx=np.arange(n,dtype=np.int64);Z=np.array([1-2*(xx>>i&1)for i in range(N)],dtype=np.int16).T
 cols=[(Z[:,i]!=Z[:,j]).astype(np.int16)for i,j in combinations(range(N),2)];ety=[]
 for m in range(2**(q-1)):
  z=[1-2*(m>>i&1)for i in range(q)]
  if (m.bit_count()&1)!=((r+1)&1):continue
  assert sum(z)!=0;ety.append(z)
 sl=((Z[:,:q]@np.asarray(ety,dtype=np.int16).T)==0).astype(np.int16);A=np.column_stack([*cols,sl]);assert not A[0,:].any();A[0,:]=1
 return A.astype(np.int64)
def local(A,p,V):
 # Work mod p^(V+2), so lifting once beyond predicted maximum detects any omitted higher valuation.
 mod=p**(V+2);assert mod*mod+mod<2**62;A=A.astype(np.int64)%mod;val=[]
 for d in range(V+2):
  g=0
  while min(A.shape)>0:
   col=np.nonzero(A[0,:]%p)[0]
   if len(col):i=0;j=int(col[0])
   else:
    ij=np.argwhere(A%p); 
    if len(ij)==0:break
    i,j=map(int,ij[0])
   if i:A[[0,i],:]=A[[i,0],:]
   if j:A[:,[0,j]]=A[:,[j,0]]
   inv=pow(int(A[0,0]),-1,mod);A=(A[1:,1:]-(A[1:,:1]*inv%mod)*A[:1,1:])%mod;g+=1
  val.extend([d]*g)
  if A.shape[1]==0:break
  assert (A%p==0).all();A//=p;mod//=p
 assert not A.shape[1]
 return collections.Counter(val)
def elems(r):
 kk=[]
 for j in range(1,r//2+1):
  a,b=comb(2*r,r)*comb(r,j),2*comb(2*r,2*j);assert a%b==0;kk.append((a//b,comb(2*r,2*j)//(2 if 2*j==r else 1)))
 return kk
def main():
 for q,N in[(6,6),(6,8),(8,8),(8,9),(10,10)]:
  r=q//2;ks=elems(r);B=matrix(q,N);assert B.shape[1]==1+comb(N,2)+sum(t for _,t in ks)
  for p in(3,5,7,11):
   target=collections.Counter({0:1+comb(N,2)});
   for k,t in ks:target[v(k,p)]+=t
   got=local(B,p,max(target));assert target==got,(q,p,target,got)
   print('q',q,'N',N,'p',p,'direct valuations',dict(got),flush=True)
 for r in range(3,8):
  ks=elems(r);print('q',2*r,'character sums/multiplicities',ks,'odd exponent',lcm(*(k>>v(k,2) for k,_ in ks)))
 print('PASS full direct odd Smith valuations on all tested actual incidence matrices.')
if __name__=='__main__':main()
