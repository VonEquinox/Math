"""Use LLL only to propose short kernel trades; every accepted trade and positive witness is independently checked in all 62 original integer equations."""
from punctured_strict_residue_primal import *
import scipy.linalg as sl
q=json.loads((p/'pair-residue11-sparse-lift.json').read_text());Cs=[tuple(c)for c,f,x in q['rows']];v=np.array([x for c,f,x in q['rows']],int);deck=np.array([f for c,f,x in q['rows']],int);V=[s for s in range(64)if s not in(0,3)];M=np.array([[row(s,c)for c in Cs]for s in V]);y=M@v;assert y.min()>=11
def GS(T):
 Q,R=np.linalg.qr(T.astype(float).T,mode='reduced');diag=np.diag(R);return R.T/diag[None,:],diag**2,Q.T
def LLL(T):
 d=len(T);u,N,qr=GS(T);k=1;steps=0
 while k<d:
  for j in range(k-1,-1,-1):
   n=round(u[k,j])
   if not n:continue
   T[k]-=n*T[j];u[k,:j]-=n*u[j,:j];u[k,j]-=n
  mu=u[k,k-1]
  if N[k]>=(.79-mu*mu)*N[k-1]:
   k+=1;continue
  NN=N[k]+mu*mu*N[k-1];former=N[k-1];r=N[k]/NN;s=mu*former/NN;N[k]=r*former;N[k-1]=NN;u[k,k-1]=s
  if k>1:u[[k,k-1],:k-1]=u[[k-1,k],:k-1]
  if k+1<d:
   a=u[k+1:,k-1].copy();b=u[k+1:,k].copy();z=a-mu*b;u[k+1:,k]=z;u[k+1:,k-1]=b+s*z
  T[[k,k-1]]=T[[k-1,k]];k=max(k-1,1);steps+=1
  if steps%1500==0:u,N,qr=GS(T)
 print('proposed LLL swaps',steps,flush=True);return T
n=len(Cs);rng=np.random.default_rng(452);best=q['depth'];Ds=[]
for alpha in(60,200,600):
 o=rng.permutation(n);T=np.c_[np.eye(n,dtype=int),alpha*M.T];T=LLL(T[o].copy());D=T[np.max(abs(T[:,n:]),axis=1)==0,:n];assert not (M@D.T).any();print('genuine null trades',len(D),'maximum length',int(np.einsum('ij,ij->i',D,D).max()),flush=True)
 if len(D)>0:
  u,N,qr=GS(D)
  for j in range(len(D)-1,-1,-1):v-=round(qr[j]@v/(np.sign(qr[j]@D[j])*np.sqrt(N[j])))*D[j]
  Ds+=list(D);tr=np.array(Ds);dd=np.einsum('ij,ij->i',tr,tr)
  for rep in range(2500):
   dot=tr@v;t=np.rint(-dot/dd).astype(int);val=2*t*dot+dd*t*t;j=val.argmin()
   if val[j]>=0:break
   v+=t[j]*tr[j]
  assert np.array_equal(M@v,y);t=max(0,max((-v+deck-1)//deck));print('native signed amplitude',v.min(),v.max(),'depth',t,flush=True)
  if t<best:
   best=int(t);K=int(11+360*t);mm=int(27+870*t);q1=dict(k=K,m=mm,depth=int(t),rows=[(list(c),int(ff),int(z))for c,ff,z in zip(Cs,deck,v)],demands=y.tolist());(p/'pair-residue11-short-lift.json').write_text(json.dumps(q1))
