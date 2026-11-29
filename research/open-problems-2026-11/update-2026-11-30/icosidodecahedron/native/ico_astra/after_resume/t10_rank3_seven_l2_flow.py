"""For exactly m=3 or4 forced row-line groups, the matrix of their node
imbalances has ordinary rank <= m-3. A bridge in any group forces a
nonzero imbalance, and two singleton groups can be proportional only
if they use opposite true directions of the same native K6 edge."""
from collections import Counter,defaultdict
from pathlib import Path
import json,os
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
A=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
Q=json.loads((P/'t10_rank3_seven_shorts_candidates.json').read_text())
def br(m):
 e=[(j,*A[j])for j in m];r=[]
 for i,a,b in e:
  S={a};L=[a]
  for x in L:
   for j,u,v in e:
    if j==i:continue
    if x==u and v not in S:L.append(v);S.add(v)
    if x==v and u not in S:L.append(u);S.add(u)
  if b not in S:r.append(i)
 return r
T=Counter();out=[]
for w,k,b,ps,J,groups in Q:
 if k!=2:continue
 if len(groups)==3:
  if any(br(g)for g in groups):
   T[w,'rank zero nodes forced by independent 3 lines']+=1;continue
 else:
  assert len(groups)==4
  u,v=[g[0]for g in groups if len(g)==1]
  if frozenset(A[u])!=frozenset(A[v]):
   T[w,'rank1 nodes but two nonproportional solitary edges']+=1;continue
 T[w,'left']+=1;out.append((w,b,ps,J,groups))
assert len(out)==0,out[:4]
print('minimal seven short patterns with two opposite pairs',dict(T),'PASS',flush=True)
