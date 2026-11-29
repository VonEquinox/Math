"""Test simultaneous rank-five true 2×3 footprints and the all-real K6
signed cone restrictions for the noncoplanar big8 subfamily of (6,2,1)."""
from real_rays import *
from native_global_balance_joint_exact import Gp
from itertools import combinations
from collections import Counter
from refined_cnf import load
from functools import lru_cache
import json
P=Path(__file__).resolve().parent
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
A=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
C=json.loads((P/'t10_rank5_grid8_cases.json').read_text())
D={int(k):x for k,x in json.loads((P/'t10_triangle_all_envelopes.json').read_text()).items()};assert len(D)==160
S=load(False);W=list(map(list,zip(*S)));p=ref(W)[0];W=[[r[i]for i in p]for r in W]
@lru_cache(None)
def full(m):return len(ref([r for j,r in enumerate(W)if m>>j&1])[0])==4
C0=set()
for ident,b,s,M,trace in C:
 c=len(s);n=M.bit_count();assert c in [6,7]
 if c==7:
  assert n in [8,9]
  # All seven shared with nine induced edges were excluded outright by
  # exact two-by-three numerical additive tests (also if only eight chosen).
  if n==9:continue
  if full(M):C0.add(M)
 else:
  assert n in [7,8]
  if n==8:
   if full(M):C0.add(M)
  else:
   for j in range(30):
    if M>>j&1:continue
    z=M|(1<<j)
    if full(z):C0.add(z)
print('all real a priori noncoplanar eight-column receiver masks',len(C0),flush=True)
Q=[]
for d,B in sorted(D.items()):
 for u in sorted(C0):
  if d&u or not any(u&a==u for a in B):continue
  deg=Counter(x for i,e in enumerate(E)if (d|u)>>i&1 for x in e)
  if len(deg)==6 and min(deg.values())>=2:Q.append((d,u))
print('simultaneous noncoplanar eight receivers and true small triangle masks',len(Q),flush=True)
(P/'t10_triangle_noncoplanar8_candidates.json').write_text(json.dumps(Q,separators=(',',':'))+'\n')
