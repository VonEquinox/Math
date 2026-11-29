"""Finite restricted constructive search. Positive witnesses only. All LP/solver failure states ignored."""
from pathlib import Path
import itertools as it,collections,numpy as np,sys
from scipy.optimize import Bounds,milp,LinearConstraint
P=Path(__file__).resolve().parent;lab=range(7);V=[s for s in range(1,128)if s.bit_count()<=3];B=[t for t in it.product(range(6),repeat=7)if sum(t)==5];K=[b for b in B if max(b)==1];F=[b for b in B if b not in K];E=[i for i in V if i.bit_count()==2]
def hit(b,v):return sum(b[i]for i in lab if v>>i&1)==v.bit_count()-1
M=np.array([[hit(b,v)for b in F]for v in V]+[[1]*len(F)],int);Kcut={int(sum(1<<j for j in lab if not b[j])):b for b in K}
def sm(p,x):return sum(1<<p[j]for j in lab if x>>j&1)
perms=[(p,{v:sm(p,v)for v in V})for p in it.permutations(lab)]
for m in (2,3,4,1,5):
 gs={*it.combinations(E,m)};ng=0
 while gs:
  tree=min(gs);ng+=1;G=[];f=set(tree)
  for p,im in perms:
   o=tuple(sorted(im[k]for k in tree));gs.discard(o)
   if o==tree:G.append(im)
  cuts=[Kcut[e]for e in E if e not in f];cutsum=np.array([sum(hit(b,v)for b in cuts)for v in V]);S={*it.combinations_with_replacement((1<<j for j in lab),2)}
  while S:
   x,y=min(S)
   for im in G:S.discard(tuple(sorted([im[x],im[y]])))
   L=np.array([11-(v==x)-(v==y)for v in V]);U=L-cutsum;nr=27-len(cuts);U=np.append(U,nr)
   res=milp(np.zeros(len(F)),integrality=np.ones(len(F)),bounds=Bounds(0,nr),constraints=LinearConstraint(M,U,[np.inf]*63+[nr]),options={'time_limit':2.5,'mip_rel_gap':0});print(len(cuts),tree,ng,x,y,res.status,flush=True)
   if res.x is not None:
    z=np.rint(res.x).astype(int);val=M@z
    if val[-1]!=nr or np.any(val<U):continue
    outs=cuts+[b for b,j in zip(F,z)for _ in range(j)];assert len(outs)==27
    dv={v:sum(hit(b,v)for b in outs)for v in V};assert sum(max(0,11-h)for h in dv.values())<=2
    print('TRUE',tree,x,y,collections.Counter(dv.values()),*(''.join(map(str,o))for o in outs),flush=True);(P/'two-fixed-certificate.txt').write_text(' '.join(''.join(map(str,v))for v in outs));quit()
