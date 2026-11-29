"""Unrestricted integral orbit-histogram relaxation. Integral multiplicities do not posit symmetry of an eleven-rectangle family."""
from midpoint_dual import *
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix,vstack
def run_o():
 z=np.load('/tmp/ico_mid_all.npy');PP,II,ss,V,mem=prepare();d=np.r_[np.load(RFILE)['sizes'],2*ss].astype(int);rr=np.load(RFILE)['reps'];num=len(rr);fullsel=np.array([full(int(a),road)for a,b,w in rr]);# approximate unrestricted fractional RRCB
 w,opt,load=small_lp(z,d,fullsel,5,6);print('reference mixed 5 complete/6 incomplete LP fractional demand ratio of 11 relative to capacity',opt,flush=True)
 # Select all truly necessary averaged constraints: 10 cell orbits + 994 strict-pair orbits, plus integral cuts. Can solve first using only 10+known tight pair orbit representatives.
 J={i for i in range(10)};J.update(map(int,np.flatnonzero(w>1e-10)));qu=np.zeros(len(rr),dtype=bool);sc=np.array([full(int(b),vc) for a,b,w in rr]);nmis=np.array([sum(not(int(b)>>i&1 or int(b)>>j&1)for i,j in vc)for a,b,k in rr]);additional=[(~fullsel).astype(int),(~sc).astype(int),(nmis>=2).astype(int)];adr=[2,3,1];
 for t in range(20):
  js=sorted(J);F=np.vstack([np.ones(num,dtype=int),*additional,z[:,js].T]);lb=np.r_[11,adr,d[js]];ub=np.r_[11,[np.inf]*(len(lb)-1)];res=milp(np.zeros(num),integrality=np.ones(num),bounds=Bounds(np.zeros(num),np.full(num,11)),constraints=LinearConstraint(csr_matrix(F),lb,ub),options={'time_limit':80,'mip_rel_gap':0});print('phase',t,'quotas',len(js),'status',res.status,'has',res.x is not None,flush=True)
  if res.x is None:return
  x=np.rint(res.x).astype(np.int64);assert x.sum()==11 and (x>=0).all();sl=z.T@x-d;bad=np.flatnonzero(sl<0);print('exact bad lo/number',int(min(sl)),len(bad),'nonzero',[(i,int(x[i]))for i in np.flatnonzero(x)],flush=True)
  if not len(bad):print('ORBITAL RRCB INTEGRAL HISTOGRAM FEASIBLE, ignores geometric compatibility',flush=True);(here/'orbit_hist_feasible.json').write_text(json.dumps([[int(i),int(x[i])]for i in np.flatnonzero(x)])+'\n');return
  J.update(map(int,bad[np.argsort(sl[bad])[:min(20,len(bad))]]))
if __name__=='__main__':run_o()
