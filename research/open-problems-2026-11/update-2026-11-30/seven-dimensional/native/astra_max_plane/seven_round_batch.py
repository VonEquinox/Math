"""Unrestricted values from any verified positive orbit multiset, with a bound on orbit-excess slack."""
from seven_round_search import build,R
from seven_cutoff import go as table
from scipy.optimize import milp,LinearConstraint,Bounds
import numpy as np
import sys,json,warnings,contextlib,io
warnings.filterwarnings('ignore',message='Unrecognized options')
def run(name,limit,theta,mode,seconds):
 with contextlib.redirect_stdout(io.StringIO()):tab=table()
 A,G,ps,w=build(name);w=np.array(w);n=len(w);size=A[-1];rr=sorted(range(1,140),key=lambda j:(-tab[j][0],j));todo=0
 for j in rr:
  if tab[j][0]<=theta:continue
  k0=j*113%140;ms=min([tab[j][0],limit+1]+[json.loads(f.read_text())['k']for f in R.glob('seven_round_j%03d_k*.json'%j)])
  # Start at last k below target threshold, then try smaller if first was possible.
  kk=list(range(k0,ms,140));kk.sort(key=lambda z:(z>theta,-z if z<=theta else z));qq=[k for k in kk if k>0]
  for k in qq:
   m=(363*k+j)//140;ids=np.flatnonzero(size<=m);Z=A[:,ids];mn=[k]*n+[m];mx=[k+int(3*j//p)for p in w]+[m]
   if mode==0:obj=np.zeros(len(ids))
   else:obj=np.array([sum(sum(c<0 for c in a)for a in G[z])for z in ids],dtype='float')
   x=milp(obj,integrality=np.ones(len(ids)),bounds=Bounds(0,m//size[ids]),constraints=LinearConstraint(Z,mn,mx),options={'time_limit':seconds,'threads':1,'presolve':True,'mip_rel_gap':1,'random_seed':91+mode})
   if x.x is None:continue
   z=np.rint(x.x).astype('int64');assert min(z)>=0 and min(Z[:-1]@z)>=k and Z[-1]@z==m
   C={c:int(t)for idx,t in zip(ids,z)if t for c in G[idx]}
   assert sum(C.values())==m and min(sum(h for c,h in C.items()if sum(c[i]for i in range(7)if S>>i&1)==1)for S in range(1,128))>=k
   out=dict(n=7,k=k,m=m,j=j,group=name,planes=[dict(normal=c[:7],mult=h)for c,h in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',name,j,k,m,flush=True);break
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))
