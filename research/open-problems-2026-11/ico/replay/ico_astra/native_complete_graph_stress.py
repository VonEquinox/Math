"""A compact exact K6 flow model for all 30 native failure rows. Rebuild solely from the original triangle and pentagon incidences, without atlas labels or numerical tolerances. This identification is in stress space, not geometrical equivalence of P with a permutahedron."""
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction as F
import json
D=Path(__file__).resolve().parent
def go():
 H=json.load((D.parent/'ico_mining/ico_exact.json').open())['facets'];A=[[int(j in f)*(1 if len(f)==3 else -1)for f in H]for j in range(30)];R=[list(map(F,r))for r in zip(*A)];p=[];d=0
 for c in range(30):
  if not any(r[c]for r in R[d:]):continue
  k=next(i for i in range(d,len(R))if R[i][c]);R[d],R[k]=R[k],R[d];z=R[d][c];R[d]=[v/z for v in R[d]];R=[r if i==d else [s-r[c]*u for s,u in zip(r,R[d])]for i,r in enumerate(R)];p.append(c);d+=1
 free=[i for i in range(30)if i not in p];assert len(p)==25 and len(free)==5;K=[tuple((-R[p.index(i)][k]if i in p else int(i==k))for k in free)for i in range(30)];assert all(v==int(v)for r in K for v in r);K=[tuple(map(int,r))for r in K];S=set(K);O=(0,)*5;assert len(S)==30 and O not in S
 sub=lambda a,b:tuple(x-y for x,y in zip(a,b));Q=next((O,*Z)for Z in combinations(sorted(S),5)if all(sub(x,y)in S for x,y in combinations(Z,2)));All={sub(x,y):(i,j)for i,x in enumerate(Q)for j,y in enumerate(Q)if i!=j};assert set(All)==S and len(All)==30
 # Because differences span the same 5-space as K, the six selected simplex points are affinely independent. Check it without determinant shortcuts.
 K6=[All[q]for q in K];assert len(set(K6))==30;V=[[int(u==i)-int(v==i)for i in range(6)]for u,v in K6];assert all(sum(A[i][f]*V[i][j]for i in range(30))==0 for f in range(32)for j in range(6));assert all(sum(A[i][f]*K[i][j]for i in range(30))==0 for f in range(32)for j in range(5));print('PASS rank native A=25. All 30 EXACTLY the 30 oriented differences of a 5-simplex, so all native residuals are vector-valued circulations on bidirected K6. Six simplex points:',Q,'native edge labels',K6,flush=True)
 vs=json.load((D.parent/'ico_mining/ico_exact.json').open())['vertices'];assert all(K6[vs.index([[-a,-b]for a,b in v])]==(K6[j][1],K6[j][0])for j,v in enumerate(vs))
 V0=(D/'ten_nine/k6Native.json');V0.write_text(json.dumps(dict(simplex=Q,edge=K6),separators=(',',':')));return K6
if __name__=='__main__':go()
