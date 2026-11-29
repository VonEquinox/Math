from lowsolve import *
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
Q=sp.Matrix(lo.tolist());h=hermite_normal_form(Q,D=sp.ZZ(4**21*3**35));inv=h.inv();den=sp.ilcm(*[x.q for x in inv]);M=np.array((inv*den).tolist(),dtype='int64')
print('det',h.det(),'den',den,'diag',Counter(h.diagonal()),flush=True)
k=31
for id in [0,6,11,12,13,14,15,16]:
 p=P[id][0];tW=W@target(k,p);keep=[]
 for i,s in enumerate(open(f'hi-{k}-{id}.jsonl')):
  x=tuple(json.loads(s));d=(F[:,x].sum(1)-tW)[P4+P2]//8
  if not np.any(M@d%int(den)):keep.append((i,x))
 print(id,len(keep),[i for i,x in keep][:12],flush=True);(path/f'lattice-high-{k}-{id}.jsonl').write_text(''.join(json.dumps([i,list(x)])+'\n' for i,x in keep))
