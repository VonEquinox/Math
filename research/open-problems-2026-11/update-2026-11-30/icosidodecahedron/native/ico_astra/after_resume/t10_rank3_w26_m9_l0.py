"""No opposite pairs: original W26, M9, all actual native cases.
The possibly one-use shape has only a genuinely allowed support."""
from t10_rank3_m7_raw import *
from collections import Counter
from itertools import combinations
from t10_rank3_m7_axis_flow import merge,flow
E0=json.loads((P/'t10_rank3_w26_m9_base_graphs.json').read_text())
S,_=data0();SV=[sum(1<<i for i,x in enumerate(v)if x!=O)for v in zip(*S)]
ZB={}
for E,Z,meta in GS:
 if meta[0][-1]==26:ZB.setdefault(tuple(map(tuple,E)),[]).append(Z)
assert len(ZB)==16 and sum(map(len,ZB.values()))==46
O0=[];T=Counter()
for l in (P/'t10_rank3_w26_m9_base_l0_candidates.dat').open():
 ix,b,m0,ex=map(int,l.split());assert not m0
 E,X,Y,F=E0[ix];E=tuple(map(tuple,E))
 Ys=[j for j in range(30)if Y>>j&1];ep=[j for j in range(30)if ex>>j&1]
 G=[set(j for j in Ys if F[i]>>j&1) for i in range(len(X))if i!=b]
 grp=merge([{j}for j in Ys+ep]+G)
 assert flow(grp)=='stay'
 ds=[sum(1<<j for j in g)for g in grp]
 pl=[sum(g<=set(p)for g in G)for p in grp]
 for j,p in enumerate(grp):pl[j]+=sum(e in p for e in ep)
 if max(pl)>5:
  T[len(X),'plane triple quota']+=1;continue
 D=ALL^(Y|ex);E00=[D|next(q for q in ds if f&q==f) for i,f in enumerate(F)if i!=b]
 for Z in ZB[E]:
  R=[RALL^Z[x]for i,x in enumerate(X)if i!=b]+[SV[j]for j in ep]
  DD=E00+[D|(1<<j)for j in ep]
  assert len(R)==len(DD)==9
  if any(rk(r,ALL)-rk(r,d)<2 for r,d in zip(R,DD)):
   T[len(X),'literal rank deficient']+=1;continue
  O0.append((ix,b,ex,R,DD,grp));T[len(X),'stay']+=1
print('no pairs W26 exact physical raw upper',dict(T),'survivors',len(O0),flush=True)
(P/'t10_rank3_w26_m9_l0_raw.json').write_text(json.dumps(O0,separators=(',',':'))+'\n')
