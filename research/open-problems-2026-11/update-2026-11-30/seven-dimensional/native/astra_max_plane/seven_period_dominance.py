"""Minimal orbitwise completion of an actual 140-period under C3xC3; this is only a construction probe."""
import itertools,json
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from one_excess_symmetry import norm
R=Path(__file__).parent/'certificate_examples'
def search(q=6):
 D=json.loads((R/'first_period_n7_k140.json').read_text());W=Counter({tuple(z['normal'])+(2-sum(z['normal']),):z['multiplicity'] for z in D['planes']});un=list(norm(7,None));ix={c:i for i,c in enumerate(un)};ws=np.array([W[c]for c in un]);X=np.array([[s>>i&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(un).T[:7,:]==1).astype('int32');l=[]
 labels=range(8);mxl=0
 for a in itertools.combinations(labels,3):
  for b in itertools.combinations(sorted(set(labels)-set(a)),3):
   if a>b:continue
   fix=sorted(set(labels)-set(a)-set(b));G=[]
   for x,y in itertools.product(range(3),repeat=2):
    p=list(labels)
    for O,h in [(a,x),(b,y)]:
     for i,label in enumerate(O):p[label]=O[(i+h)%len(O)]
    G.append(p)
   maxes={}
   for c,t in W.items():
    O={tuple(c[i]for i in p)for p in G};v=max(W[z]for z in O)
    for z in O:maxes[ix[z]]=v
   tot=sum(maxes.values());hi=max(sum(v for z,v in maxes.items()if A[s,z])for s in range(127))
   l.append((tot,hi,a,b,fix,G,maxes))
 print('best raw completions',[(x[0],x[1],x[2],x[3])for x in sorted(l,key=lambda a:a[:2])[:8]],flush=True)
 for tot,hi,a,b,fix,G,maxes in sorted(l,key=lambda a:a[:2])[:q]:
  if hi>394 or tot>1019:continue
  low=np.array([maxes.get(i,0)for i in range(len(un))]);S=set(un);orbs=[]
  while S:
   c=min(S);O={tuple(c[i]for i in p)for p in G};S-=O;orbs.append(sorted(ix[z]for z in O))
  Z=np.stack([A[:,O].sum(axis=1)for O in orbs],axis=1);cand=np.unique(Z,axis=0,return_index=True)[1]
  for fix0 in fix:
   e=sum(1<<j for j in a+(fix0,));e=min(e,255^e);t=np.array([393+int(s==e)for s in range(1,128)])-A@low
   if min(t)<0:continue
   res=milp(np.zeros(len(orbs)),integrality=np.ones(len(orbs)),bounds=Bounds(0,200),constraints=LinearConstraint(Z[cand],t[cand],t[cand]),options={'time_limit':9,'mip_rel_gap':1,'presolve':True})
   if res.x is None:continue
   mult=low-ws
   for O,x in zip(orbs,np.rint(res.x).astype('int64')):mult[O]+=x
   y=A@mult;assert min(mult)>=0 and all(h==253+int(s==e)for s,h in enumerate(y,1))
   w=dict(n=7,k=253,m=int(sum(mult)),E=e,planes=[dict(normal=c[:7],mult=int(h))for c,h in zip(un,mult)if h]);(R/'seven_singledefect_253.json').write_text(json.dumps(w,separators=(',',':'))+'\n');print('success',tot,hi,a,b,e,flush=True);return
if __name__=='__main__':search()
