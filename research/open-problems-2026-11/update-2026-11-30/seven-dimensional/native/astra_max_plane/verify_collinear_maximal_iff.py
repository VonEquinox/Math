"""Two genuinely different checks: (A) the predicted joint Hermite division
test on visible local jets of polynomial graphs, (B) original native (x,y)
Hasse evaluation over the entire red coordinate algebra; no inverse local
maps, residues, E_j, or generating-function identity enter (B)."""
import numpy as np, math
from verify_delayed_staircase import P,poly,conv,powpoly,erem,hpoly
from verify_guardo_first_jumps import basis,dtype_poly,mult,rowrank
from verify_guardo_multipuncture import evalblock
def plus(a,b,u=1):
 z=np.zeros(max(len(a),len(b)),dtype=np.int64);z[:len(a)]+=a;z[:len(b)]+=u*b;return z%P
def term(z,d,c):return plus(z,poly([0]*d+[c]))
def strip(z):
 while len(z) and not z[-1]:z=z[:-1]
 return z
def rem(z,Q):return strip(erem(strip(z),Q))
def squarefree(z):
 u,v=z.copy(),strip(z[1:]*np.arange(1,len(z))%P)
 while len(v):u,v=v,erem(u,v)
 return len(u)==1
def make(t,a,orderh,defect):
 H=hpoly(t);q,r=divmod(a,t); assert r==0
 # F=y-f(x); f=H^q or H^q+H^h. A=1 exactly.
 f=powpoly(H,q)
 if orderh<q:f=plus(f,powpoly(H,orderh))
 b=a+t-1;K=[H]+[poly([3+j+i*j for i in range(t-j+1)]) for j in range(1,t+1)]
 G=K+[poly([])]*(b-t-1)+[poly([1])]
 if defect=='slope':G[0]=plus(G[0],conv(H,poly([0,1])))
 if isinstance(defect,int):
  j=defect-1;G[j]=term(G[j],max(0,t-j+1),1)
 for coeff in range(1,20):
  G[b]=poly([coeff]);s=poly([])
  for v in reversed(G):s=plus(conv(s,f) if len(s) else poly([]),v)
  assert len(s)==a*b+1 and not len(rem(s,H))
  red=np.polynomial.polynomial.polydiv([0],[1])[0] if False else np.zeros(len(s)-t,dtype='int64')
  z=s.copy()
  for j in range(len(red)-1,-1,-1):
   red[j]=z[t+j];z[j:j+t+1]=(z[j:j+t+1]-red[j]*H)%P
  assert not np.any(z)
  red=red*pow(int(red[-1]),-1,P)%P
  if squarefree(red) and all(sum(int(c)*pow(i,k,P) for k,c in enumerate(red))%P for i in range(1,t+1)):break
 else:raise ValueError('many bad reductions')
 return H,f,G,red,b
def check(t,a,orderh,defect,mm):
 H,f,G,red,b=make(t,a,orderh,defect);N=len(red)-1;mx=max(mm);maxD=mx*a+a-2-(mx-1)
 col=basis(2,maxD);xx=dtype_poly([0,1],red);yy=dtype_poly(f,red);mons={(0,0):dtype_poly([1],red)}
 for i,j in col[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 ntest=0
 for m in mm:
  # Direct hidden–joint–factor checker with A=(F-F|L)/y=1, no curve root evaluation.
  eligible=not len(rem(f,powpoly(H,m)))
  if eligible:
   for l in range(m):
    rr=rem(G[l],powpoly(H,m-l))
    if len(rr)-1>t-l and len(rr):eligible=False;break
  D=m*a+a-2-(m-1);cols=basis(2,D);ders=basis(2,m-1);R=np.zeros((N*len(ders),len(cols)),np.int32)
  for k,(p,q) in enumerate(ders):
   for j,(u,v) in enumerate(cols):
    if u>=p and v>=q:R[k*N:(k+1)*N,j]=math.comb(u,p)*math.comb(v,q)%P*mons[u-p,v-q]%P
  W=np.vstack([R]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)]);h=rowrank(W)-rowrank(R)
  assert h==int(eligible),(t,a,m,defect,h,eligible)
  print('native a,b,t,F-contact,defect,m,D,dim',a,b,t,orderh,defect,m,D,h,flush=True);ntest+=1
 return ntest
todo=[(2,6,3,None,[2,3,4]),(2,6,3,'slope',[2,3]),(2,6,3,3,[2,3]),(2,6,2,None,[2,3]),(2,8,4,4,[2,3,4]),(2,8,4,None,[3,4]),(3,9,3,None,[2,3]),(3,9,3,3,[2,3]),(3,9,2,None,[2,3])]
print('PASS',sum(check(*c) for c in todo),'independent raw rank vs Hermite division at full gain.',flush=True)
