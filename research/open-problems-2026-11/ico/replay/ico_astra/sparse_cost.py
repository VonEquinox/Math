"""Fractional orbit separation with two resources: number of rectangles and number of signed-shore memberships. Initial oracle includes maximal rectangles only; not yet a valid general obstruction without trimmed oracle."""
from midpoint_dual import *
def opt(C,d,cost,cap,n,R=11):
 N,t=C.shape;indices=set(map(int,np.argmax(C,axis=0)));budget=np.r_[np.zeros(t),R,cap*n][None,:]
 for it in range(80):
  ids=sorted(indices);A=np.zeros((len(ids),t+2));A[:,:t]=C[ids];A[:,-2]=-1;A[:,-1]=-cost[ids];r=linprog(np.r_[-d,0,0],A_ub=np.r_[A,budget],b_ub=np.r_[np.zeros(len(ids)),1.],bounds=(0,None),method='highs');assert r.success
  w=r.x[:t];u,v=r.x[-2:];nz=np.flatnonzero(w>1e-10);lp=C[:,nz]@w[nz]-v*cost;bad=np.flatnonzero(lp>u+1e-8)
  if not len(bad):return w,u,v,float(-r.fun)
  indices.update(map(int,bad[np.argsort(lp[bad])[-min(20,len(bad)):]]))
 return w,float(max(lp)),v,float(-r.fun)
def run_c():
 rr=np.load(RFILE)['reps'];Z=np.load('/tmp/ico_mid_all.npy');PP,II,ss,V,mem=prepare();d=np.r_[np.load(RFILE)['sizes'],2*ss].astype(int);out=[]
 for side in range(2):
  capcost=np.array([int(z[side]).bit_count()for z in rr]);
  for cap in [2,3,4]:
   w,u,v,target=opt(Z,d,capcost,cap,[32,30][side]); nz=np.flatnonzero(w>1e-10);q=[([E[a]for a in mem[i-10][0]]if i>=10 else[orbs[i][2][0]],float(w[i]))for i in nz];out.append(dict(side=side,cap=cap,target=target,maxload=u,penalty=v,terms=q));(here/'sparse_cost_scout.json').write_text(json.dumps(out)+'\n');print('side signed cap',side,cap,'DUAL relaxed over *only maximal* family',target,'nonzero',len(q),'w scale',u,v,flush=True)
if __name__=='__main__':run_c()
