from native_graph_k5_cal2_support_atlas import *
from itertools import permutations
from collections import Counter
z=t/'cal2';M=json.load((z/'leftCoreProof.json').open());native={v:int(j)for j,v in M['match'].items()};ar={v:u for u,v in native.items()};GP=[{u:ar[b[j]]for u,j in native.items()}|{-1:-1}for a,b,g in gperm];res=[]
for a,b in [(3,5),(4,4),(3,6),(4,5)]:
 ns=a*b+9-a-b;area={};ct=0
 for l in(z/f'extraRemaining{a}{b}.dat').open():
  mask,*u=map(int,l.split());q=u[:ns];params=[u[ns+j*4:ns+4*j+4]for j in range(9)];assert len(params[-1])==4;defkey=None
  for h in GP:
   V0=[[h[q[i*b+j]]for j in range(b)]for i in range(a)];vlast=tuple(h[j]for j in q[a*b:]);gs=[V0]+([list(zip(*V0))]if a==b else[])
   for v in gs:
    for pi in permutations(range(a)):
     ss=tuple(sorted(tuple(v[i][j]for i in pi)for j in range(b)))+vlast
     if defkey is None or ss<defkey:defkey=ss
  if defkey not in area:area[defkey]=(a,b,q,params)
  ct+=1
 res+=list(area.values());print('genuine target 20 and internal coordinate relabel equivalence',a,b,ct,'to',len(area),flush=True)
(z/'leftNativeFinalModels.json').write_text(json.dumps(res,separators=(',',':')))
