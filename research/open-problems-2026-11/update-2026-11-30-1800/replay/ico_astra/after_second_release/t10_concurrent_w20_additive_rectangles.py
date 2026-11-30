"""Exact positive-projective 2x2 saturations among seven known W20 endpoints."""
from replay_common import *
import json
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
exec(p[p.index('from native_global'):p.index('P=set()')])
D=[]
for h,be,U,Y,z in models((20,)):
 t=vertex(Y,z)
 if tuple(sorted(t))==k:
  D.append((be,U,t))
assert len(D)==1
be,U,t=D[0];M={x:i for i,x in enumerate(t)}
O=[U[M[Vt[j]]]for j in Vs]
B=ref(O)[0];assert len(B)==5
X=[tuple(u[i]for i in B)for u in O]
S0=[];Z=Counter();q=Counter()
for I in combinations(range(14),7):
 J=mask(I);F0=[i for i,u in enumerate(Hh)if u.bit_count()==2 and u&J==u]
 if len(F0)!=9:continue
 # 4 positive factors admit the stated additive relation exactly when
 # the relevant oriented relation can be chosen on opposite diagonals.
 V0=[];Y=set();R0=Counter()
 for RR in combinations(I,4):
  k0=ref([X[j]for j in RR])[0];R0[len(k0)]+=1
  if len(k0)==3:
   c=ker(list(zip(*(X[j]for j in RR))))[0];L=[i for i,y in zip(RR,c)if sign(y)>0];Q=[i for i,y in zip(RR,c)if sign(y)<0]
   if len(L)!=2 or len(Q)!=2:continue
   V0.append((tuple(L),tuple(Q)))
  if len(k0)<3:q['points rank below3']+=1
 print('W20 7 shape block',J,'targets',F0,'rank hist',dict(R0),'number of rectangles',len(V0),flush=True)
 Z[len(V0)]+=1
 S0.append((J,mask(F0),V0))
assert len(S0)==8
print('positive-projective rectangle distribution among the eight true 7-point blocks',dict(Z),'rank<3',dict(q),flush=True)
(R/'t10_concurrent_w20_additive_rectangles.json').write_text(json.dumps(S0,separators=(',',':'))+'\n')
