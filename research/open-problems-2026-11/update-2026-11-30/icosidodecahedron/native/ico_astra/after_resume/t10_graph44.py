"""Physical 4+4+1 pair-group terminal graph, one common true calibrated source.
Input 103 exact real graph strata from replay_t9_rank3.py --graph-atlas.
No numerical supports or factorization existence inferred from a pass."""
from pathlib import Path
import json,sys,os
from itertools import combinations
from collections import Counter
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
sys.path[:0]=[str(H),str(H.parent/'ico_mining')]
g=json.loads((P/'rank5_all_real_graphs.json').read_text())
from gale_full_vertex_space import prep,ref,U
from polar_threelevel_pencils import O,neg,mul,sumq
S,_,_=prep(30);re=ref(list(map(list,zip(*S))))[0];assert len(re)==4
V=[tuple(S[i][j]for i in re)for j in range(30)]
K=[]
for abc in combinations(range(30),3):
 m=sum(1<<j for j in abc)
 if any(m&s==m for s in K):continue
 x,r=ref([list(V[i])for i in abc]);assert len(x)==3
 e=next(i for i in range(4)if i not in x);n=[O]*4;n[e]=U
 for i,j in enumerate(x):n[j]=neg(r[i][e])
 k=sum(1<<j for j,v in enumerate(V)if sumq(mul(a,b)for a,b in zip(n,v))==O)
 assert k&m==m;K.append(k)
assert all(any((k>>a)&(k>>b)&(k>>c)&1 for k in K)for a,b,c in combinations(range(30),3))
K=sorted(set(k for k in K if k.bit_count()>=5));print('literal real planes ≥5',Counter(k.bit_count()for k in K),flush=True)
A=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];assert len(A)==30
def flow(q):
 e=[j for j,(a,b)in enumerate(A)if q>>j&1];C=[[]for i in range(6)]
 for j in e:
  a,b=A[j];C[a].append((b,j));C[b].append((a,j))
 for j in e:
  a,b=A[j];reach={a};stk=[a]
  for c in stk:
   for i,t in C[c]:
    if t!=j and i not in reach:reach.add(i);stk.append(i)
  if b not in reach:return False
 return True
U0=(1<<30)-1
N=Counter();rem=[]
for ig,(E,meta) in enumerate(g):
 E=[tuple(e)for e in E];ds=Counter(v for e in E for v in e)
 V0=[x for x,n in ds.items()if n>=2];assert len(V0)<=14
 maps={v:dict()for v in V0}
 for z in [4,5]:
  for s in combinations(V0,z):
   h=set(s);D=sum(1<<j for j,e in enumerate(E)if set(e)<=h)
   assert D.bit_count()<=z
   if D.bit_count()!=z:continue
   C=[D]if z==5 else [D|(1<<j)for j in range(30)if not D>>j&1]
   C=[m for m in C if any(m&k==m for k in K)]
   if not C:continue
   for v in s:
    for m in C:maps[v].setdefault(m,[]).append((s,D))
 for v,L in maps.items():
  for a,b in combinations(sorted(L),2):
   if a&b:continue
   N['disjoint exact 5+5 col masks']+=1
   for j in range(30):
    q=1<<j
    if q&(a|b) or not flow(a|q) or not flow(b|q):continue
    # Every node has true failure; original K5 forces at least one
    # nonzero incident edge, then flow implies incident degree ≥2.
    d=Counter(x for k,e in enumerate(A)if (a|b|q)>>k&1 for x in e)
    if len(d)<6 or min(d.values())<2:continue
    N['K6 localized 5+5+1 co-spectrum']+=1
    rem.append((ig,v,a,b,j,L[a],L[b]))
print('terminal (4,4,1) graph counts',dict(N),'remain',len(rem),flush=True)
(P/'t10_graph44_cases.json').write_text(json.dumps(rem,separators=(',',':'))+'\n')
