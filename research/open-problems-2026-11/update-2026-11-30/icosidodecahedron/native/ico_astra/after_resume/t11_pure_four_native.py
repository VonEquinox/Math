from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations
from collections import Counter
import json
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def flow(J):
 for j in J:
  a,b=E[j];L={a}
  while True:
   k=len(L)
   for i in J:
    if i==j:continue
    v,w=E[i]
    if v in L or w in L:L|={v,w}
   if len(L)==k:break
  if b not in L:return False
 return True
S,_=data0();W=tuple(tuple(v)for v in zip(*S))
# Choose rank-four coordinate rows, not individual matrix columns.
p=ref(W)[0];assert len(p)==4
W=[tuple(w[i]for i in p)for w in W]
T=Counter();P0=[]
for I in combinations(range(30),4):
 if not flow(I):continue
 a=[W[j]for j in I]
 K=ker(list(zip(*a)));T['actual 4 coflow',len(K)]+=1
 if len(K)!=1:continue
 u=K[0];p=[i for i,v in enumerate(u)if sign(v)>0];q=[i for i,v in enumerate(u)if sign(v)<0]
 assert len(p)==len(q)==2
 M=sum(1<<j for j in I)
 pp=[E[I[i]]for i in p];qq=[E[I[i]]for i in q]
 pair=lambda x:x[0]==x[1][::-1]
 T['antipodal pairs' if pair(pp) and pair(qq) else 'nonantipodal']+=1
 P0.append((M,list(I),list(p),[[str(a),str(b)]for a,b in u]))
print('physically exact coplanar K6-cycle covers',dict(T),flush=True)
(P/'t11_pure_four_native.json').write_text(json.dumps(P0,separators=(',',':'))+'\n')
