"""Physical upper of 7 receivers for six short shapes. In W20 all extremal
dense sets fail necessary common divergence. W22 audited through its extra
mandatory source square and both actual two-column classes."""
from replay_common import *
from math import comb
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
Y=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
def flood(J,e,v):
 u={v}
 while True:
  z=set(u)
  for j in J:
   if j!=e and z.intersection(K[j]):u.update(K[j])
  if u==z:return u
@lru_cache(None)
def pure(q):
 J=list(bits(q))
 return all(K[e][1]in flood(J,e,K[e][0])for e in J)
def shape_cover(B):
 full=[set(r)for r in B]
 S=sorted(v for v,u in Counter(i for r in B for i in r).items()if u>=2)
 C=Counter();sets=[]
 for d in range(7):
  for J in combinations(S,d):
   X=set(J);k=sum(i<=X for i in full)+6-d;C[d,k]+=1
   if not k>=7:continue
   assert k==7 and d==6
   T=mask(i for i,e in enumerate(full)if e<=X)
   sets.append((X,T))
 return S,sets
W0={}
for E,Z,p in Y:
 if p[0][-1] not in (20,22):continue
 S,sets=shape_cover(E)
 if p[0][-1]==22:
  # N+1=22 is the exact lower budget for this model. Prove separately that
  # all structural shared points must be used, not merely could be used.
  C0=Counter();sm=mask(S);em=[mask(e) for e in E]
  z=sm
  while True:
   C0[z.bit_count()+30-sum(e&z==e for e in em)]+=1
   if z==0:break
   z=(z-1)&sm
  assert min(C0)==22 and C0[22]==1
  assert len(S)+30-sum(e&sm==e for e in em)==22
 G=[set(a)if set(a)<=set(S)else {-(j+1)} for j,a in enumerate(E)]
 W0[p[0][-1],tuple(tuple(x)for x in E)]=(E,Z,S,sets,G)
C=Counter();out=[]
for (w,E0),(E,Z,S,ss,G) in W0.items():
 C[w,'six shape capacity attained']+=len(ss)
 for J,F in ss:
  if not pure(F):continue
  C[w,'pure dense union']+=1
  if w==20:raise RuntimeError('unexpected pure W20')
  for L in combinations(bits(F),4):
   H=Counter(p for i in L for p in E[i])
   if len(H)!=4 or set(H.values())!={2}:continue
   q=mask(L);r=F^q
   for b in H:
    if len(set.union(*(G[v]for v in bits(r)))-{b})>3:continue
    C['true root square and dense triple']+=1
    S0=[]
    for u,v in combinations([i for i in range(30)if not F>>i&1],2):
     if len((G[u]|G[v])-{b})>2:continue
     p=(1<<u)|(1<<v)
     if pure(p|q)and pure(p|r):S0.append(p)
    for a,c in combinations(S0,2):
     if a&c or not pure(a|c):continue
     C['pairwise coflow']+=1
     out.append((E0,list(sorted(J)),q,r,b,a,c))
assert not out
print('all literal W20/W22 graph records',len(W0),dict(C),'remaining',len(out),flush=True)
(P/'t10_generic_two_dense_six_budget_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
