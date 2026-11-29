"""Exact proper-8 projection of a 3D cube over the last physical octagon.
The 6 quadrilateral faces impose exact coplanarity constraints on lift heights."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations
from collections import Counter
import json
S=list(zip(*data0()[0]));P0=ref(S)[0];V=[tuple(v[j]for j in P0)for v in S];E=(Q(1),Q(0))
def bits(x):return [j for j in range(x.bit_length())if x>>j&1]
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
src=(P/'t11_grid_8_pure_plane.py').read_text();exec(src[src.index('def hull_order'):src.index('def gtypes')])
D=json.loads((P/'t11_grid_8_pure_plane_after_small4.json').read_text())
C=Counter();live=[]
for q,f,m,carrier,R in D:
 J=hull_order(bits(q));B0=ref([V[j]for j in J])[0];assert len(B0)==3
 W=[tuple(V[j][i]for i in B0)for j in J]
 FF=[bits(255^b)for b in carrier];Z=[]
 for F in FF:
  L=ker(list(zip(*(W[i]for i in F))));assert len(L)==1
  t=[O]*8
  for i,w in zip(F,L[0]):t[i]=w
  Z.append(t)
 K=ker(Z);C['lift plane nullity',len(K)]+=1
 if len(K)==3:continue
 if len(K)>4:raise RuntimeError('optional open >1 independent lift height')
 z=next(g for g in K if len(ref([*map(list,zip(*W)),g])[0])>3)
 X=[(*w,h)for w,h in zip(W,z)]
 assert len(ref(X)[0])==4
 Hh=[]
 for F in FF:
  k=ker([X[j]for j in F]);assert len(k)==1
  w=[dot(k[0],v)for v in X];a=next(t for t in w if t!=O);w=[div(t,a)for t in w]
  if any(sign(t)<0 for t in w)or len([t for t in w if t!=O])!=4:
   C['nonphysical lift heights']+=1;break
  Hh.append(w)
 else:
  print('actual exact projectively determined cube',q,f,m,'heights',z,flush=True)
  for r in range(32):
   a=[h for h,d in zip(Hh,R)if d>>r&1];x=[S[j][r]for j in J]
   if not any(y!=O for y in x):continue
   ok=False
   for k in range(1,min(4,len(a))+1):
    for Y in combinations(a,k):
     p,Z=ref([(*b,d)for b,d in zip(zip(*Y),x)])
     if p==list(range(k))and all(sign(o[-1])>=0 for o in Z[:k]):ok=True;break
    if ok:break
   if not ok:
    C['exact coefficient-cone fails']+=1;print('one raw row fails',r,flush=True);break
  else:live.append((q,f,m,carrier,R,[[[str(a),str(b)]for a,b in row]for row in Hh]))
print('exact calibrated cube heights on remaining proper planar eight',dict(C),'live',len(live),flush=True)
(P/'t11_grid_8_plane_last_lift_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
