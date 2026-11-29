"""Check the independent raw-exponent capacities on an actual finite-field white witness.
For each exterior subset J, run full-degree polynomial interpolation along generic
affine lines in its squared coordinates, keeping the interior labels fixed."""
import sys,json,itertools as it,numpy as np,math,random
from four_79_fixed_factor import p,N,D,S,weights,bs,sub,inv,pw,lower_coefs
from pathlib import Path
def blocks(z,C):
 B=sum(z)*inv[5]%p
 if not B:return None
 t=[(1-x*inv[B])*inv[4]%p for x in z];e=[1]+[0]*5
 for x in t:
  for j in range(5,0,-1):e[j]=(e[j]+x*e[j-1])%p
 v=C.copy()
 for j in range(4):v=v*pw[e[j+2],S[:,j]]%p
 W=np.bincount(weights,weights=v,minlength=N+1).astype('int64')%p
 h={0:np.array([1]+[0]*N,dtype='int64')};base=[bs*pw[x,:N+1]%p for x in t];U=[]
 for m in range(32):
  if m:
   bit=m&-m;h[m]=np.convolve(h[m^bit],base[bit.bit_length()-1])[:N+1]%p
  if m in sub:
   l=(D-m.bit_count())//2;U.append(pow(B,l,p)*(np.cumsum(h[m][:l+1],dtype='int64')[::-1]@W[:l+1])%p)
 return U
def run(path):
 d=json.load(open(path));C=np.array(d['coefficients'],dtype='int64');rng=random.Random(621473);out={}
 for m in (1,2,3):
  J=(1<<m)-1;d=4-m;b=(1,2,5)[d-1]
  for trial in range(3):
   a=rng.choices(range(1,p),k=5);u=rng.choices(range(1,p),k=m)+[0]*(5-m);grid=[];Y=[]
   for x in range(p):
    V=blocks([(v+w*x)%p for v,w in zip(a,u)],C)
    if V is not None:grid.append(x);Y.append(V)
    if len(grid)==N+1:break
   from five_centered_kernel import tail_kernel
   V=pw[grid,:N+1].copy();ker,_,free=tail_kernel(np.hstack((V,np.eye(N+1,dtype='int32'))),p);iv=-ker[:N+1];P=iv.astype('int64')@np.array(Y,dtype='int64')%p
   for z,T in enumerate(sub):
    e=(T&J).bit_count();bound=79-b*(4+e);NZ=np.flatnonzero(P[:,z]);actual=int(NZ[-1]) if len(NZ) else -1
    assert actual<=bound,(m,T,e,bound,actual);key=(m,T.bit_count(),e,bound);out[key]=max(out.get(key,-1),actual)
 for k,v in sorted(out.items()):print(k,'highest seen',v,'slack',k[3]-v)
 print('PASS 144 complete univariate degree checks, all parity branches, three exterior sizes',flush=True)
if __name__=='__main__':run(sys.argv[1])
