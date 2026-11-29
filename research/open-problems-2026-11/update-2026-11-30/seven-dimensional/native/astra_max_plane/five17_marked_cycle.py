"""Fix all six edges of a six-cycle in an arbitrary 5D 17-sheet 7-cover. Maximize other 11 to any affine maximal (even additional cuts). Explore with whole D6 and subgroups; every YES verified natively and saved. Numeric NO never used as a proof."""
from five7_cut_frontier import gen
from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
import json,sys,numpy as np
P=Path(__file__).parent;E=tuple((i,(i+1)%6)for i in range(6));E=tuple(tuple(sorted(e))for e in E);full,cuts,H=gen();J={tuple(v):j for j,v in enumerate(H)};fixed=[J[(1,*[int(i in e)for i in range(6)])]for e in E];R=7-full[fixed].sum(axis=0);t=11;per=[p for p in permutations(range(6))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)]
def grouped(aut,pin,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint,linprog
 from scipy.sparse import csc_matrix
 ix={h:i for i,h in enumerate(H)};T=set(range(len(H)));C=[];O=[]
 while T:
  j=min(T);d,*v=H[j];o=sorted({ix[(d,*[v[i]for i in p])]for p in aut});T-=set(o);O.append(o);C.append(full[o].sum(axis=0))
 Z=np.c_[C,[len(q)for q in O]];tar=np.r_[R,t];lo=tar.copy();hi=np.r_[np.full(31,np.inf),t];rng=np.random.default_rng(1918+len(aut));obj=(np.array([sum(len(o)for x in())for o in O]) if False else rng.uniform(-.001,.001,len(O)));w=np.array([len(o)for o in O]);zz=milp(obj,integrality=np.ones(len(O)),bounds=Bounds(0,t//w),constraints=LinearConstraint(csc_matrix(Z.T),lo,hi),options={'threads':1,'time_limit':sec});
 if zz.x is None:return
 x=np.rint(zz.x).astype(int);ids=fixed+[k for n,o in zip(x,O)for _ in range(n)for k in o];assert len(ids)==17 and np.all(full[ids].sum(axis=0)>=7);print('native yes',len(aut),Counter(full[ids].sum(axis=0)),flush=True);(P/'certificate_examples/five17_sixcycle.json').write_text(json.dumps([H[k]for k in ids],separators=(',',':'))+'\n');return True
if __name__=='__main__':
 identity=tuple(range(6));L=[]
 for pp in per:
  S={identity};q=pp
  while q not in S:S.add(q);q=tuple(q[i]for i in pp)
  if S not in L:L.append(S)
 print('6 marked cuts, residual',R.tolist(),'groups',list(map(len,L)),flush=True)
 for g in [set(per)]+sorted(L,key=lambda x:-len(x)):
  if grouped(g,0,float(sys.argv[1])if len(sys.argv)>1 else 6):break
