"""Full geometric class upper certificate: how many opposite facet or vertex axes must a single label miss? Also required linear mass."""
from midpoint_dual import *
def run_it():
 p='/tmp/ico_mid_all.npy';rr=np.load(RFILE)['reps'];Z=np.load(p);PP,II,ss,V,mem=prepare();D=np.r_[np.load(RFILE)['sizes'],2*ss];saved=[]
 for side,pair in enumerate([road,vc]):
  count=np.array([sum(not(a>>i&1 or a>>j&1)for i,j in pair)for a in (int(q[side])for q in rr)])
  for t in range(1,8):
   idx=np.flatnonzero(count<=t);C=Z[idx];# 1,004-column raw LP; no true-cover symmetry assumption
   res=linprog(-D,A_ub=C,b_ub=np.ones(len(C)),bounds=(0,None),method='highs');assert res.success;print('side',side,'all labels miss <=',t,'geom orbits',len(idx),'fractional rec lower',-res.fun,flush=True)
   if -res.fun<=11+1e-7:break
   w=res.x
   for scale in (10,100,1000,10000,1000000):
    v=np.floor(w*scale+.5).astype(np.int64);nz=np.flatnonzero(v)
    if len(nz)==0:continue
    bd=int((C[:,nz]@v[nz]).max());dem=int(D@v)
    if dem>11*bd:break
   assert dem>11*bd
   terms=[([E[x]for x in mem[i-10][0]]if i>=10 else [orbs[i][2][0]],int(v[i]))for i in nz];saved.append(dict(side=side,t=t,demand=dem,maxload=bd,terms=terms));(here/'even_size_duals.json').write_text(json.dumps(saved)+'\n');print('integer',dem,bd,terms,flush=True)
if __name__=='__main__':run_it()
