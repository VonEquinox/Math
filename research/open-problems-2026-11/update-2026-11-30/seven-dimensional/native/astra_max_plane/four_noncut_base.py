"""Small no-cut endpoint constructors, arbitrary real. Nonmaximalized noncuts may safely be increased to an inclusion-maximal noncut (not to a cut)."""
from four_truecuts import *
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import csc_matrix
import json,sys
def test(k,m,od):
 allowed=sorted(v for v in D if v not in cut and not any(v!=h and(h&v)==v for h in D if h not in cut));A=np.array([[(h>>v)&1 for h in allowed]for v in pts]+[[1]*len(allowed)]);print('maximal among noncuts',len(allowed),flush=True)
 for sec in [3,10,40]:
  z=milp(np.zeros(len(allowed)),integrality=np.ones(len(allowed)),bounds=Bounds(0,m),constraints=LinearConstraint(csc_matrix(A),[k]*15+[m],[np.inf]*15+[m]),options={'threads':1,'mip_rel_gap':0,'time_limit':sec})
  if z.x is not None:
   x=np.rint(z.x).astype(int);assert min(x)>=0 and min(A[:15]@x)>=k and sum(x)==m;W={str(h):int(v)for v,h in zip(x,allowed)if v};Path(od,f'k{k}-m{m}-c0.json').write_text(json.dumps(W,separators=(',',':')));print(k,m,'native YES',flush=True);return
  print(k,m,'open',z.message,flush=True)
if __name__=='__main__':test(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
