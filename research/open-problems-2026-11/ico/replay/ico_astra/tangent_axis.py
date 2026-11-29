"""First-order unrestricted continuation scout at simultaneous axial radius φ/2.
No numerical tangent result is, alone, a lower bound on extension complexity.
"""
from left_fiber import *
from construct_ico import fl
import numpy as np
from scipy.optimize import linprog,least_squares
from scipy.sparse import coo_matrix,hstack,eye,vstack

def start(exact=False):
 S,J,F0=run();H=[F[f][1] for f in fs];u=[list(t)for t in zip(*[a for a,b in F0])];V=[list(b) for a,b in F0];sig=(Fraction(0),Fraction(1,2));new=[]
 for j in [0,1]:
  t=[add(h,mul(sig,sub(S[i][j],h))) for i,h in enumerate(H)];ind,_=ref(list(zip(*u)));dim=len(ind);R=[]
  for sub0 in combinations(range(11),dim):
   M=[[u[i][k] for k in sub0]+[t[i]]for i in ind];pv,re=ref(M)
   if pv!=list(range(dim)):continue
   z=[q[-1] for q in re];
   if any(sign(v)<0 for v in z):continue
   q=[O]*11
   for k,val in zip(sub0,z):q[k]=val
   if q not in R:R.append(q)
  def avg(ls):
   vv=O
   for zz in ls:vv=add(vv,zz)
   return div(vv,(len(ls),0))
  mid=[avg(z) for z in zip(*R)];new.append(mid);print('all endpoint row-coef vertices',j,len(R),'maximum possible support',sum(v!=O for v in mid),flush=True)
 v=[list(l[:2])+a for a,l in zip(V,zip(*new))];assert J==list(range(2,30));
 if exact:return [[div(z,H[i]) for z in row] for i,row in enumerate(u)],v,[[div(x,H[i]) for x in row] for i,row in enumerate(S)],sig
 # Positive exact row scaling normalizes each target+LHS; factor columns further equilibrated by max just for conditioning.
 uf=np.array([[fl(div(z,H[i])) for z in u[i]] for i in range(32)]);vf=np.array([[fl(z) for z in q]for q in v]);ss=np.array([[fl(div(z,H[i]))for z in a] for i,a in enumerate(S)]);tt=ss.copy();tf=fl(sig);tt[:,:2]=1+tf*(ss[:,:2]-1);assert np.max(abs(tt-uf@vf))<1e-10
 norm=np.max(uf,axis=0);uf=uf/norm;vf=vf*norm[:,None];return ss,tf,uf,vf

def jac(u,v):
 m,k=u.shape;n=v.shape[1];pa,lb=np.nonzero(u!=0);q,c=np.nonzero(v!=0);ix=[];jx=[];xx=[]
 for i in range(m):ix.extend(i*n+c);jx.extend(i*k+q);xx.extend(v[q,c]);
 for j in range(n):ix.extend(pa*n+j);jx.extend(m*k+lb*n+j);xx.extend(u[pa,lb]);
 return coo_matrix((xx,(ix,jx)),shape=(m*n,m*k+k*n)).tocsr()
def tang():
 ss,tf,u,v=start();A=jac(u,v);ds=np.zeros_like(ss);ds[:,:2]=ss[:,:2]-1;vec=np.r_[u.ravel(),v.ravel()];bounds=[(0,None) if x==0 else (None,None) for x in vec];res=linprog(np.zeros(len(vec)),A_eq=A,b_eq=ds.ravel(),bounds=bounds,method='highs');print('numerical LP, full one-sided tangent cone, dt=1',res.status,res.message,flush=True)
 # ℓ_∞ smallest derivative residual as diagnostic and candidate Farkas. Exact replay is separate.
 nr,nv=A.shape;one=-np.ones((nr,1));Aup=vstack([hstack([A,one]),hstack([-A,one])]).tocsr();bup=np.r_[ds.ravel(),-ds.ravel()];obj=np.r_[np.zeros(nv),1.];r=linprog(obj,A_ub=Aup,b_ub=bup,bounds=bounds+[(0,None)],method='highs');print('min max tangent-equation residual',r.fun,flush=True)
 if res.success:
  du=res.x[:u.size].reshape(u.shape);dv=res.x[u.size:].reshape(v.shape);np.savez('/tmp/ico32tangent.npz',u=u,v=v,du=du,dv=dv,ss=ss,tf=tf)
 if r.success:
  y=r.ineqlin.marginals[:nr]-r.ineqlin.marginals[nr:];out=[(int(i//30),int(i%30),float(z))for i,z in enumerate(y)if abs(z)>1e-8];print('dual nonzero',len(out),flush=True);(here/'tangent_dual_scout.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':tang()
