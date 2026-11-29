'''Exact rank-specialization certificate for Guardo–Van Tuyl Conj.2.5(1) on GENERIC line grids. F_p full column rank for one integer-coefficient line arrangement lifts to Q and to a nonempty Zariski-open family; never infer char-zero deficiency from modular deficiency. One forced row/column factor per line not through removed point is stripped first.''' 
import numpy as np, sys,random,math,itertools,time
from five_centered_low_peak import low_peak_full

def getlines(a,p,seed):
 rnd=random.Random(seed); slopes=rnd.sample(range(1,p),2*a)
 while True:
  L=[(s,rnd.randrange(1,p)) for s in slopes];verts=[]
  for (x,b),(y,c) in itertools.combinations(L,2):
   t=(b-c)*pow(y-x,-1,p)%p;verts.append((t,(x*t+b)%p))
  if len(set(verts))==len(verts):return L

def make(a,m,p,seed=63028,strip=True):
 L=getlines(a,p,seed); D=a*m-1-2*(a-1)*strip
 X=np.array([(i,n-i) for n in range(D+1) for i in range(n+1)],dtype=np.int32);ix,iy=X.T
 C=np.array([[math.comb(v,s)%p if s<=v else 0 for v in range(D+1)] for s in range(m)],dtype=np.int32)
 rows=[]
 for i,(a1,b1) in enumerate(L[:a]):
  for j,(a2,b2) in enumerate(L[a:]):
   if i==j==0:continue
   mu=m-strip*((i!=0)+(j!=0));x=(b1-b2)*pow(a2-a1,-1,p)%p;y=(a1*x+b1)%p
   z=np.arange(D+1); xx=np.array([[(int(C[s,v])*pow(x,v-s,p))%p if v>=s else 0 for v in range(D+1)] for s in range(mu)],dtype=np.int32); yy=np.array([[(int(C[s,v])*pow(y,v-s,p))%p if v>=s else 0 for v in range(D+1)] for s in range(mu)],dtype=np.int32)
   for u in range(mu):
    for v in range(mu-u):rows.append((xx[u,ix]*yy[v,iy]%p).astype(np.uint8))
 A=np.array(rows);print('a,m,D,p,strip,rawshape,lines:',a,m,D,p,strip,A.shape,L,flush=True);return A
if __name__=='__main__':
 a,m,p,seed=map(int,sys.argv[1:5]);strip=(int(sys.argv[5]) if len(sys.argv)>5 else 1);start=time.monotonic(); A=make(a,m,p,seed,strip);v=low_peak_full(A,p);print('full column rank, pivots, time:',v,round(time.monotonic()-start,2),flush=True)
