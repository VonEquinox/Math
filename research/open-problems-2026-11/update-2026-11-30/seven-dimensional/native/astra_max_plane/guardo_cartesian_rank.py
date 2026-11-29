'''Simplified lower certificate: two independent real Cartesian alphabets, using univariate inverse powers. If full rank occurs even on this special locus, the ordinary rank is full on a Zariski-open family of all line grids.''' 
import sys,numpy as np, math,random,time
from five_centered_low_peak import low_peak_full

def run(a,m,p,seed):
 rand=random.Random(seed);U=rand.sample(range(1,p),a-1);V=rand.sample(range(1,p),a-1);h=m-1
 def get(T):
  B=np.zeros((m,a-1),np.int64);B[0,0]=1
  for t in range(1,m):
   f=[1]+[0]*t
   for c in T:
    g=[math.comb(t+i-1,i)*pow(c,i,p)%p for i in range(t+1)]; f=[sum(f[j]*g[i-j] for j in range(i+1))%p for i in range(t+1)]
   for j in range(1,min(a-2,t)+1):B[t,j]=j*pow(t,-1,p)*f[t-j]%p
  return B
 X,Y=get(U),get(V);i0,j0=np.array([(i,n-i) for n in range(h) for i in range(n+1)]).T;A=[]
 for u in range(a-1):
  for v in range(a-1-u):
   if not u+v:continue
   for i in range(u,h-v+1):
    ii=i-i0;jj=h-i-j0;A.append(((ii>=0)*(jj>=0)*X[ii,u]*Y[jj,v]%p).astype(np.uint8))
 A=np.array(A);print('a,m,p,seed,shape,reciprocal axes',a,m,p,seed,A.shape,U,V,flush=True);print('full',low_peak_full(A,p),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
