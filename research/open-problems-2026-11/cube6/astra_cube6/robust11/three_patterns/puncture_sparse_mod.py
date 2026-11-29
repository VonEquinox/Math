"""Finite cyclic-product coset BFS on a proposed 60-column basis. Every output solves the full 62 original integer equations by direct multiplication."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'puncture_sparse_lift.py').read_text().split('for it in range(60):')[0])
from collections import deque
import math
for it in range(150):
 cols=sl.qr(F*(.55+rng.random(len(C)))[None,:],pivoting=True)[2][:60];iv=np.linalg.inv(F[:,cols]);old=None;step=0
 while step<22:
  A=iv@F;fl=abs(A);small=np.argwhere((fl>1e-6)&(fl<.999999))
  probes=np.sort(rng.choice(A.size,45,replace=False));vals=A.reshape(-1)[probes].copy();vals=vals[abs(vals-np.rint(vals))>.00001]
  if len(vals):
   ds=np.arange(1,2401);ad=np.abs(ds[:,None]*vals[None,:]-np.rint(ds[:,None]*vals[None,:]));dg=np.where(ad.max(axis=1)<.0003)[0] if ad.size else []
   denom=1+int(dg[0])if len(dg)else 0
  else:denom=1
  if denom:
   Pmat=np.rint(denom*A).astype(np.int64)
   if np.array_equal(F[:,cols]@Pmat,denom*F):break
  if not len(small):break
  # Try to keep the actual projected basis reasonably conditioned.
  scores=fl[small[:,0],small[:,1]];ln=np.where((scores>=.007)&(scores<.5))[0]
  if len(ln):i,j=small[ln[rng.integers(len(ln))]]
  else:i,j=small[np.argmax(scores)]
  cols[i]=j;iv=np.linalg.inv(F[:,cols]);step+=1
 else:continue
 if not denom or not np.array_equal(F[:,cols]@Pmat,denom*F):continue
 yy=ys[0];qy=np.rint((iv@yy[rs])*denom).astype(np.int64);assert np.array_equal(F[:,cols]@qy,denom*yy[rs]);d=denom;J=[i for i in range(len(C))if i not in set(cols)];K=np.ascontiguousarray((Pmat[:,J].T%d).astype(np.int16));kl=[i for i in range(len(J))if K[i].any()];rng.shuffle(kl);ql=tuple((qy%d).tolist());base=bytes(np.zeros(60,dtype=np.int16));target=np.array(ql,dtype=np.int16).tobytes();vis={base:None};Q=deque([base]);found=False
 while Q and target not in vis and len(vis)<60000:
  s=Q.popleft();z=np.frombuffer(s,np.int16)
  for j in kl:
   t=((z+K[j])%d).tobytes()
   if t not in vis:vis[t]=(s,J[j]);Q.append(t)
 print('basis',it,'denom',d,'Bmax',round(abs(A).max()),'BFS',len(vis),'found',target in vis,flush=True)
 if target not in vis:continue
 v=np.zeros(len(C),dtype=np.int64);key=target
 while key!=base:
  key,j=vis[key];v[j]+=1
 w=(qy-Pmat@v);assert not np.any(w%d);v[cols]+=w//d;assert np.array_equal(M@v,yy);store(v,yy)
 B=np.array([j for j in J if np.all(Pmat[:,j]%d==0)]);D=[]
 for j in B:
  w=np.zeros(len(C),int);w[j]=1;w[cols]=-Pmat[:,j]//d;D.append(w)
 for sign in (1,-1):
  for r,j in enumerate(J):
   for k in J[:r]:
    u=Pmat[:,j]+sign*Pmat[:,k]
    if np.any(u%d):continue
    w=np.zeros(len(C),int);w[j]=1;w[k]=sign;w[cols]=-u//d;D.append(w)
 for j in J:
  u=Pmat[:,j];g=math.gcd(d,*map(int,u));w=np.zeros(len(C),int);w[j]=d//g;w[cols]=-u//g;D.append(w)
 D=np.array(D);assert not (M@D.T).any()
 for rep in range(5000):
  # Exact integer kernel steps; variable-length steps rather than only +/- one move.
  dotD=D@v;dd=np.einsum('ij,ij->i',D,D);u=np.rint(-dotD/dd).astype(int);gain=2*dotD*u+dd*u*u;i=gain.argmin()
  if gain[i]>=0:break
  v+=u[i]*D[i]
 store(v,yy)
 if best<1000:break
