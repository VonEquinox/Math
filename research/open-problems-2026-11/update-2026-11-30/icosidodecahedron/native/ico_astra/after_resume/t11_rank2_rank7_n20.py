"""Fixed rank-five calibrated slope W20, 20 positive circuits, raw rank2.
The only surviving short profile (8,4) consists of literal 2x4 and 2x2
families plus a singleton. 4 small forms must be l=4 distinct native rays."""
from real_rays import *
from collections import Counter
from itertools import combinations,permutations
from t10_s3_three_w20_saturated import G
import json
E,Z,_=G[0];E=[tuple(e)for e in E]
P0=Counter(j for e in E for j in e);J=sorted(p for p,q in P0.items()if q>=2);DS=[j for j,(a,b)in enumerate(E)if a not in J or b not in J];assert len(J)==14 and len(DS)==6
B=[(1<<(14+DS.index(j)))if j in DS else ((1<<J.index(a))|(1<<J.index(b)))for j,(a,b)in enumerate(E)]
S,_=data0();V=list(map(list,zip(*S)));I=ref(V)[0];V=[tuple(a[i]for i in I)for a in V];
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
Q0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())
@lru_cache(None)
def pure(S):
 A=[j for j in range(30)if S>>j&1]
 for j in A:
  u,v=K[j];J={u};m=0
  while len(J)>m:
   m=len(J)
   for k in A:
    if k==j:continue
    a,b=K[k]
    if a in J or b in J:J.update((a,b))
  if v not in J:return False
 return True
@lru_cache(None)
def actualcuts(F):
 return set(i for j in range(30)if F>>j&1 for i in K[j])
D0=[];q=Counter();Out=[]
for O0 in combinations(DS,4):
 Oset=sum(1<<j for j in O0);M=ker([V[j]for j in O0]);
 if len(M)!=1:continue
 Fsmall=[J0 for k in ('3','4')for J0 in Q0[k]if J0&Oset==J0]
 if not Fsmall:continue
 D0.append((O0,Fsmall));q['actual small 4-set with 3/4-flow']+=1
 Sel=[i for i in range(20)if i<14 or DS[i-14]not in O0];assert len(Sel)==16
 for C in combinations(Sel,8):
  allow=sum(1<<i for i in C);Y=[j for j in range(30)if B[j]&allow==B[j]]
  if len(Y)<7:continue
  q['possible short large label set with 7 physical contacts']+=1
  for k in (7,8):
   for J0 in combinations(Y,k):
    Fbig=sum(1<<j for j in J0)
    if not pure(Fbig):continue
    for f in Fsmall:
     if k+f.bit_count()<11 or len(actualcuts(f|Fbig))<6:continue
     q['actual F shapes before original joint grid']+=1;Out.append((O0,allow,Fbig,f))
print('real W20 right shapes four plus pure row classes', D0,flush=True)
print('all exact B5,N20 two native axes, first geometry cover',dict(q),flush=True)
(P/'t11_rank2_rank7_n20.json').write_text(json.dumps(dict(E=E,Z=Z,J=J,D=DS,K=K,states=Out),separators=(',',':'))+'\n')
