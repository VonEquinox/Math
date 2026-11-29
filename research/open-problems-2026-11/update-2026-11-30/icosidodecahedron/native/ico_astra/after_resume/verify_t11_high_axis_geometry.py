from real_rays import *
from itertools import combinations
from collections import Counter
import json
S,_=data0();V=list(zip(*S));I=ref(V)[0];V=[tuple(z[i]for i in I)for z in V]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];F0=set(json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())['5'])
def pure(F):
 for e in F:
  a,b=K[e];M={a};prev=set()
  while prev!=M:
   prev=set(M)
   for x in F:
    if x==e:continue
    w,v=K[x]
    if w in M or v in M:M.update((w,v))
  if b not in M:return False
 return True
G=json.loads((P/'rank5_all_real_graph_zeros.json').read_text());cnt=Counter()
for E,Z,meta in G:
 if meta[0][-1]!=20:continue
 cnt['true degree graph records']+=1
 C=Counter(i for e in E for i in e);J=[j for j,(a,b) in enumerate(E)if C[a]==1 or C[b]==1];assert len(J)==6
 for F in combinations(J,5):
  k=sum(1<<j for j in F);assert k not in F0
  cnt['5 actual dedicated columns']+=1
  if not pure(F):continue
  cnt['K6 cycle eligible']+=1
  assert not ker([V[j]for j in F]);cnt['rank4']+=1
assert cnt['true degree graph records']==12 and cnt['5 actual dedicated columns']==72
print('PASS all true W20 outer inventories, exact Q(phi) four-rank check',dict(cnt))
