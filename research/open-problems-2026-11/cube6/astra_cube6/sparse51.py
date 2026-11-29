"""Try to shorten (not prove sparsity of) the explicit 125-plane witness; write only after direct native exact verification."""
from symsearch import *
from scipy.sparse import hstack,eye,diags,vstack
g=[cyc((0,1),(4,5,6))]
M,ro,co=sysbuild(g);y=target(51,P[0][0])[[o[0]for o in ro]]
n=len(co);mul=np.array([len(q)for q in co]);mx=np.minimum(125//mul,np.min(np.floor_divide(y[:,None],M,where=M!=0,out=np.full_like(M,125)),0))
K=vstack([hstack([csc_matrix(M),csc_matrix((len(y),n))]),hstack([eye(n),-diags(mx)]),hstack([csc_matrix((1,n)),csc_matrix(np.ones((1,n)))])],format='csc')
import time
for sec in (8,25,60):
 try:
  result=milp(np.r_[np.zeros(n),np.ones(n)],integrality=np.ones(2*n),bounds=Bounds(0,np.r_[mx,np.ones(n)]),constraints=LinearConstraint(K,np.r_[y,np.full(n,-np.inf),0],np.r_[y,np.zeros(n),25]),options={'time_limit':sec,'mip_rel_gap':0.25})
  print('heuristic solver',result.status,'objective',result.fun,flush=True)
  if result.x is None:continue
  q=np.rint(result.x[:n]).astype(int);vp=np.zeros(462,dtype=int)
  for a,b in zip(q,co):vp[b]=a
  assert sum(vp)==125 and np.array_equal(A@vp,target(51,P[0][0]))
  terms=[[''.join(str(i)for i in B[b[0]]),len(b),int(a)]for a,b in zip(q,co)if a];assert len(terms)<=25
  (path/'upper_bridge/compressed-51-orbits.json').write_text(json.dumps(terms));print('NATIVE',len(terms),terms,flush=True);break
 except Exception as e:print(e,flush=True)
