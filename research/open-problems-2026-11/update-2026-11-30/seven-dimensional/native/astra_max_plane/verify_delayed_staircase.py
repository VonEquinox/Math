"""Two independent finite-field checks of a delayed staircase:
(A) ordinary Hasse derivatives of original arguments (x,y) in the original
red-point quotient of x; (B) one-variable Taylor equations using literal
inverse B(x_P)=tau, not remainder/checkpoint formula. All arithmetic F1009.
"""
import math,sys,numpy as np
from verify_guardo_first_jumps import P, rowrank,basis,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
def conv(a,b):return np.convolve(a.astype('int64'),b.astype('int64'))%P
def hpoly(t):
 x=np.array([1],dtype='int64')
 for z in range(1,t+1):x=conv(x,np.array([-z,1]))
 return x
def poly(k):
 return np.array(k,dtype='int64')%P
def erem(u,v):
 u=u.copy();iv=pow(int(v[-1]),-1,P)
 while len(u)>=len(v):
  h=len(u)-len(v);u[h:]=(u[h:]-u[-1]*iv%P*v)%P
  while len(u) and not u[-1]:u=u[:-1]
 return u
def powpoly(h,k):
 y=poly([1])
 for _ in range(k):y=conv(y,h)
 return y
def raw(a,b,t,M,m,ks):
 H=hpoly(t);Hg=powpoly(H,M);assert len(Hg)==a+1
 for c in range(-1,-25,-1):
  red=powpoly(H,M*b-1);red[:2]=(red[:2]-poly([-c,1]))%P
  u,v=red.copy(),red[1:]*np.arange(1,len(red))%P
  while len(v):u,v=v,erem(u,v)
  if len(u)==1:break
 else:raise ValueError('red multiplicity bad')
 one=dtype_poly([1],red);xx=dtype_poly([0,1],red);yy=dtype_poly(Hg,red);mons={(0,0):one};N=len(one)
 dmax=m*a+a-2-min(ks)
 for i,j in basis(2,dmax)[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 der=basis(2,m-1);cols=basis(2,dmax);A=np.zeros((N*len(der),len(cols)),dtype=np.int32)
 for i,(u,v) in enumerate(der):
  for j,(s,q) in enumerate(cols):
   if s>=u and q>=v:A[N*i:N*(i+1),j]=math.comb(s,u)*math.comb(q,v)%P*mons[s-u,q-v]%P
 for k in ks:
  D=m*a+a-2-k;nn=len(basis(2,D));rr=A[:,:nn];Z=np.vstack([rr]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)])
  val=rowrank(Z)-rowrank(rr);exp=sum(max(0,1+(d-k+1)//t-k) for d in range(k,m))
  assert val==exp,(a,t,M,m,D,k,val,exp);print('raw a,b,t,M,m,D,k,true',a,b,t,M,m,D,k,val,flush=True)
 return len(ks)
def invlocal(B,site,d):
 n=d+1;x=poly([site]+[0]*d);Bp=sum(i*int(B[i])*pow(site,i-1,P) for i in range(1,len(B)))%P;iv=pow(Bp,-1,P)
 for k in range(1,n):
  z=poly([0]*n)
  for c in B[::-1]:z=conv(z,x)[:n];z[0]=(z[0]+c)%P
  x[k]=((1 if k==1 else 0)-z[k])*iv%P
 return x
def local(t,DM):
 H=hpoly(t);B=conv(H,poly([1,1]));xs=[invlocal(B,p,DM) for p in range(1,t+1)];N=DM+1
 MAX=t*(DM+1)+t;tabs=[]
 for x in xs:
  acc=[poly([1]+[0]*DM)]
  for _ in range(MAX):acc.append(conv(acc[-1],x)[:N])
  tabs.append(np.array(acc,dtype=np.int32))
 n=0
 for d in range(DM+1):
  for k in range(0,3+d//(t+1)):
   mats=[]
   for j in range(d+1):
    r=t*j+t-2-d+k
    if r<0:continue
    Q=np.zeros((r+1,t*(d+1)),np.int32)
    for i,tab in enumerate(tabs):Q[:,i*(d+1):i*(d+1)+j+1]=tab[:r+1,j::-1]
    mats.append(Q)
   A=np.vstack(mats);dim=t*(d+1)-rowrank(A);exp=(max(0,1+(d-k+1)//t-k) if k<=d else 0)
   assert dim==exp,(t,d,k,dim,exp);n+=1
 print('direct inverse Taylor all blocks, white',t,'max d',DM,'comparisons',n,flush=True);return n
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='local':print('PASS',sum(local(t,16) for t in [2,3,4,5,7]),'literal inverse systems');sys.exit()
 tot=0
 for t,M in [(2,3),(2,4),(3,4)]:
  a=t*M;b=a+t-1
  for m in range(1,M+1):
   k=m//(t+1);tot+=raw(a,b,t,M,m,[0,1] if not k else [0,k,k+1])
 print('PASS',tot,'native Hasse full red systems',flush=True)
