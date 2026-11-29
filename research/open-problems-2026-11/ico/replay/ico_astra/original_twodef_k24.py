"""Transport a genuine K_{2,4} selected source motif to a minimal equal-width contact-cone extreme ray. None of its six different labels can merge on transport, since that would give a model of width at most nineteen, already rigorously excluded. Its two shores may be swapped. Actual check uses all native real endpoint rays."""
from original_twodef_width20_locus import *
from itertools import combinations
def k24():
 D,I,u=G0();total=0
 for l in(h/'original_twodef_extreme.log').read_text().splitlines():
  if not l.startswith('test 20 '):continue
  p=list(map(Q,l.split()[2:10]));b=tuple(zip(p[::2],p[1::2]));E,NN=geom(b,I,u);print('graph at positive contact-cone extreme',b,'balanced edges',len(E),'width',cost([E]),flush=True);assert len(E)==28 and cost([E])==20
  for s in (0,1):
   A={}
   for j,x in enumerate(E):A.setdefault(x[s],{})[x[1-s]]=I[j]
   p0=[(a,b,sorted(A[a].keys()&A[b].keys()))for a,b in combinations(A,2)];mc=max(len(z)for a,b,z in p0);F=[(a,b,tuple(c)) for a,b,z in p0 for c in combinations(z,4)];print('orientation',s,'max common neighbors',mc,'K24 count',len(F),flush=True);total+=len(F)
 print('ALL actual K2,4 images at three positive extremal directions total',total,flush=True)
if __name__=='__main__':k24()
