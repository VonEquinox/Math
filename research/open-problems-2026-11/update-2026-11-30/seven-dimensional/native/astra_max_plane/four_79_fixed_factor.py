"""Native restriction to the ordinary hyperplane u1+u2=0 with all five
homogeneous roots free; certify the exact H^q cap on the finite kernel. Use
derivatives via degree154 Lagrange interpolation at 155 distinct elements."""
import numpy as np,sys,itertools as it,math,random
from pathlib import Path
from verify_79_split_witness import shapes
from descend_79_kernel import null
p=173;D=154;N=77;K=79
S=shapes(K,D);weights=S@np.array([2,3,4,5]);pw=np.array([[pow(x,j,p) for j in range(155)] for x in range(p)],dtype='int32')
bs=np.array([math.comb(2*j,j)%p for j in range(N+1)],dtype='int32')
inv=[0]+[pow(j,-1,p) for j in range(1,p)]
sub=[m for m in range(32) if m.bit_count()%2==0]
def native(u):
 B=sum(x*x for x in u)*inv[5]%p;assert B
 t=[(1-x*x*inv[B])*inv[4]%p for x in u];e=[1]+[0]*5
 for x in t:
  for j in range(5,0,-1):e[j]=(e[j]+x*e[j-1])%p
 assert not e[1];v=np.ones(len(S),dtype='int32')
 for j in range(4):v=v*pw[e[j+2],S[:,j]]%p
 h={0:np.array([1]+[0]*N,dtype='int32')};bases=[bs*pw[x,:N+1]%p for x in t];wgt=np.zeros(N+1,dtype='int32')
 for m in range(1,32):
  b=m&-m;h[m]=np.convolve(h[m^b],bases[b.bit_length()-1])[:N+1]%p
 for m in sub:
  cap=(D-m.bit_count())//2;fac=pow(B,cap,p)*math.prod(u[j] for j in range(5) if m>>j&1)%p
  wgt[:cap+1]=(wgt[:cap+1]+fac*np.cumsum(h[m][:cap+1],dtype='int32')[::-1])%p
 return (v*wgt[weights]%p).astype('uint8')
def lower_coefs(grid,R):
 # full evaluation vector to truncated power coefficients via sampled Lagrange
 whole=[1]+[0]*R
 for x in grid:
  for j in range(R,0,-1):whole[j]=(whole[j-1]-x*whole[j])%p
  whole[0]=-x*whole[0]%p
 A=[]
 for x in grid:
  if not x:
   q=[1]+[0]*(R-1)
   for y in grid:
    if not y:continue
    for j in range(R-1,0,-1):q[j]=(q[j-1]-y*q[j])%p
    q[0]=-y*q[0]%p
  else:
   q=[];last=0
   for i in range(R):last=(last-whole[i])*inv[x]%p;q.append(last)
  den=math.prod(int((x-y)%p) for y in grid if y!=x)%p;A.append([v*inv[den]%p for v in q])
 X=np.array(A,dtype='int64').T;H=pw[grid,:D+1].astype('int64');assert np.array_equal(X@H%p,np.eye(R,D+1,dtype='int64'));return X
def run(file,num=55):
 q=np.load(file);M=(q['K'] if str(file).endswith('.npz') else q).astype('float64');rng=random.Random(1395244);Cs=[]
 for i in range(num):
  a,b,c,d=[rng.randrange(1,p)for _ in range(4)];grid=[x for x in range(p) if (a*a+(x-a)**2+b*b+c*c+d*d)%p][:D+1];L=lower_coefs(grid,9)
  V=np.stack([native((a,(x-a)%p,b,c,d)) for x in grid]);U=(V.astype('float64')@M).astype('int64')%p;C=L@U%p;assert not np.any(C[:4]),(i,'mandatory H^4 failed')
  Cs.append(C)
  if i%10==9 or i+1==num:
   G=np.stack(Cs);dims=[null(G[:,:t].reshape(-1,M.shape[1])).shape[1] for t in range(4,9)]
   print(i+1,'generic restrictions; dimensions for H^4..H^8',dims,flush=True)
   if dims[1]==0:
    A=G[:,4].astype('int64').copy();ids=np.arange(len(A));det=1
    for j in range(42):
     u=j+int(np.flatnonzero(A[j:,j])[0]);A[[j,u]]=A[[u,j]];ids[[j,u]]=ids[[u,j]]
     x=int(A[j,j]);det=det*x%p;A[j]=A[j]*inv[x]%p
     A[j+1:]=(A[j+1:]-A[j+1:,j,None]*A[j])%p
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix
    assert int(DomainMatrix.from_list(G[ids[:42],4].tolist(),GF(p)).det())%p==det
    print('42 labelled order-four sites (0-based) and determinant mod173',ids[:42].tolist(),det,flush=True)
    break
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 55)
