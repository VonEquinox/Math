"""Exact pullback of each numerical quota certificate to source rectangles and genuine integer budgets. Target stabilizer coordinate permutations are derived from actual proportional Q(phi) rows AND reverse column map; a candidate never has to be symmetric. All integer dot products are positive and bounded below 2^53; use exact numpy.int64 verified below. Requires independent `verify_native_k5_cal2_shape_atlas.py` for the 78 canonical cones and `verify_native_k5_cal2_model_coverage.py` for complete state cover. Re-runs single & incompatible-pair inequalities and verifies that E-labelled noncalibrated classes were not accidentally allowed or barred the wrong fixed faces."""
from native_graph_k5_cal2_support_atlas import *
from functools import lru_cache
import numpy as np,sys
from pathlib import Path
z=t/'cal2';at=z/'shapeAtlas';perms=[[imagef(m,g)for m in range(1024)]for a,b,g in gperm];L=int(sys.argv[1]);sh=int(sys.argv[2])if len(sys.argv)>2 else 0;mo=int(sys.argv[3])if len(sys.argv)>3 else 1;Q0=json.load((z/f'parts{L}.json').open());HIT=lambda e,r:r[0]>>e[0]&r[1]>>e[1]&1
@lru_cache(maxsize=190)
def roi(D,M0):
 canon=min(p[D]for p in perms);u=next(i for i,p in enumerate(perms)if p[canon]==D);a,b,g=gperm[u];R=np.array([list(map(int,ln.split()))for ln in (at/f'{canon}.txt').read_text().splitlines()[2:]],dtype=np.int64);rows=np.zeros(len(R),dtype=np.int64);cols=rows.copy();
 for j,i in enumerate(a):rows+=((R[:,0]>>j)&1)<<i
 for j,i in enumerate(b):cols+=((R[:,1]>>j)&1)<<i
 req=sum(1<<fixed[j]for j in range(10)if M0>>j&1);v=(rows&req)==req;return rows[v],cols[v]
files={}
for file in list(z.glob(f'p{L}_*.json'))+list((z/'fastWeights').glob(f'{L}_*.json'))+list((z/'allRowWeights').glob(f'{L}_*.json')):
 q=json.load(file.open());files[q['E'],tuple(q['grp']),tuple(q['budget'])]=q
completed=0;miss=0
for i,(E,g,budget)in enumerate(Q0):
 if i%mo!=sh:continue
 key=(E,tuple(g),tuple(budget));
 if key not in files:print('OPEN no local exact proof',i,flush=True);miss+=1;continue
 q=files[key];stack=[]
 for u,n in zip(g,budget):
  D=E^u;I=[1<<j for j in range(10)if u>>j&1];assert u&~E==0
  if n==2 and len(I)==1:stack.append([D,u,2])
  elif n==3 and len(I)==2:stack.extend([[D,u,1],[D,I[0],1],[D,I[1],1]])
  else:stack.append([D,0,n])
 if budget[-1]:stack.append([E,0,budget[-1]])
 assert stack==q['stack']and sum(n for d,r,n in stack)==9;RR=[roi(d,r)for d,r,n in stack];assert [len(x)for x,y in RR]==q['counts'];c=[np.zeros(len(x),dtype=np.int64)for x,y in RR];total=0
 for w,d,e in q['w']:
  assert type(w) is int and 0<w<=10**8
  if len(e)==4:
   a,b,v,u=e;assert sign(sub(mul(S[a][b],S[v][u]),mul(S[a][u],S[v][b])))>0;fn=lambda x,y:(x>>a&y>>b&1)|(x>>v&y>>u&1);need=2-sum(HIT((a,b),r)or HIT((v,u),r)for r in hinge)
  elif e[0]<0:
   _,v=e;assert v not in H;fn=lambda x,y:x>>v&1;need=2 # for residual profiles only: every true Y row is nonzero and every profile is noncalibrated
  else:
   a,b=e;assert S[a][b]!=O;fn=lambda x,y:x>>a&y>>b&1;need=1-sum(HIT((a,b),r)for r in hinge)
  assert d==need>0;total+=w*d
  for l,((x,y),p)in enumerate(zip(RR,c)):p+=w*fn(x,y)
 assert total<2**53;cs=[int(v.max())for v in c];bind=sum(j*n for j,(_,_,n)in zip(cs,stack));assert total==q['demand']and q['limits']==cs and total>bind;completed+=1;print('exact true-direction budget verified',L,i,total-bind,flush=True)
print('COMPLETE'if not miss else'PARTIAL',L,sh,mo,'verified',completed,'not covered by this certificate family',miss,flush=True)
