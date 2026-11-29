"""Three actual failure directions must be independent if the global
residual has rank three. Overcover 10 live residual slots with the
three coordinate-kernel planes and shared coordinate axes."""
from real_rays import H,P
from native_graph_k5_planar_truecircuits import rec,cir
from itertools import combinations,product
from collections import Counter,defaultdict
import json
T={}
for n in range(1,6):
 for k in range(1,n+1):
  for c in rec(k,n):
   if max(sum(p)for p in c)>4:continue
   w=cir(c)
   I=((0,0),)+tuple(tuple(sorted(p))for p in c)
   for i,j in combinations(range(k+1),2):
    a,b=sorted((I[i], I[j]));q=(a,b,n-sum(a)-sum(b));T[q]=max(T.get(q,0),w)
   # Neither coordinate axis is present in this plane profile.
   T[((0,0),(0,0),n)]=max(T.get(((0,0),(0,0),n),0),w)
f=[0,0,1,2,4,5,7]
Y=[tuple((x,n-x))for n in range(5)for x in range(n//2+1)]
C=Counter();O=[]
for a in product(Y,repeat=3):
 if tuple(sorted(a))!=a or sum(map(sum,a))>10:continue
 for B in product(range(6),repeat=3):
  if sum(B)+sum(map(sum,a))>10:continue
  W=[sum(a[j])+sum(a[k])+B[i]for i,(j,k)in enumerate(((1,2),(0,2),(0,1)))]
  if min(W)<2 or max(W)>5:continue
  X=[T.get((*sorted((a[j],a[k])),B[i]),0)for i,(j,k)in enumerate(((1,2),(0,2),(0,1)))]
  U=[min(5,f[n+1])for n in X]
  # With exactly three independent row directions, each scalar
  # cycle class is nonempty and must contain at least two true edges.
  if sum(U)<11 or min(U)<2: continue
  C[tuple(sorted(U)),tuple(sorted(sum(q)for q in a))]+=1
  O.append((a,B,X,U))
print('three-direction pure coflow compatible shape envelopes',len(O),dict(C),flush=True)
(P/'t10_s3_three_direction_budgets.json').write_text(json.dumps(O,separators=(',',':'))+'\n')
