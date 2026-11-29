"""All pair-group upper profiles for t=10,s=2 (and optional t=11,s=2).
Uses the archived exact common-k calibrated whole-column envelopes and the
rank-six support witness. No purported solution inferred from these lists."""
from collections import Counter
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import sys,os,json
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
sys.path[:0]=[str(H),str(H.parent/'ico_mining')]
from native_graph_k5_planar_truecircuits import rec,cir
from native_global_balance_joint_exact import S,X
from residual_screen import sign,mul,sub
data=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())
E=[(i,j)for i in range(12)for j in range(30)if S[j]>>i&1]
ty=[m for m in range(1,4096)if any(s&m==m for s in S)]
W=[(1,0),(-1,1),(2,-1)]
for r in data:
 q=r['q'];w=r['w'];tot=sum(w);pv=(0,0)
 for m in ty:
  I=[i for i in range(12)if m>>i&1];K={q[i]for i in I}
  if K!={0}and not {-1,1}<=K:continue
  J=[j for j,s in enumerate(S)if s&m==m]
  for a in range(1<<len(I)):
   z={i:a>>k&1 for k,i in enumerate(I)};r0={j:min(X[j][i]-z[i]for i in I)for j in J}
   s=tuple(sum(W[X[j][i]-z[i]-r0[j]][k]*w[h]for h,(i,j)in enumerate(E)if i in z and j in r0)for k in (0,1))
   if sign(sub(s,pv))>0:pv=s
 lb=next(k for k in range(1,50)if sign(sub((tot,0),mul((k,0),pv)))<=0)
 assert lb==r['lb']
print('PASS exact rank-six weight thresholds', [q['lb']for q in data],flush=True)
# Smaller one-off shapes can be charged independently. f(0..7)
# remains 0,0,1,2,4,5,7,9 even after allowing these shapes.
f=[0,0,1,2,4,5,7,9]
raw=[];CT=Counter()
for k in range(2,11):
 for C in rec(k,10):
  o=[a+b for a,b in C]
  if max(o)>5:continue # 6 on a line -> 2+2 cut reduces rank to ≤1 with width≤11
  p=[(a*b,a+b)for a,b in C if a*b]
  if sum(k for k,n in p)<7:continue
  N=cir(C)
  if N<15:continue
  if any(min(x:=sum(C[i][int(i<r)]for i in range(k)if i!=r),10-o[r]-x)<2 for r in range(k)):continue
  part=tuple(sorted(p,reverse=True))
  g=tuple(k for k,n in part)
  CT[g]+=1
  if sum(f[min(k+1,7)]for k in g)>=11:raw.append((N,part,C))
assert sum(CT.values())==913
all1=Counter()
all2=Counter()
for N,p,C in raw:
 all1[tuple(k for k,n in p),N]+=1
 if N>=19:all2[tuple(k for k,n in p),N]+=1
assert {k for k,n in all2}=={(6,2),(6,1,1)}
print('physical possible with grouped covers ≥11',len(raw),sorted(all1.items()),flush=True)
print('if rank U=7, true balanced span rank5 gives N>=19;', sorted(all2.items()),flush=True)
print('per profile smaller-axis occupancies',Counter(tuple((k,n)for k,n in p)for _,p,_ in raw),flush=True)
(P/'t10_rank2_charts.json').write_text(json.dumps(raw,separators=(',',':'))+'\n')
