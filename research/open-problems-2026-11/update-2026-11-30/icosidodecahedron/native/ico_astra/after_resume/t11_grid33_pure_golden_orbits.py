"""Only proportional gold-grid rows 1,1,phi^{+-1}; does not claim all
projective additive 3x3 icosidodecahedron charts are covered."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations,product
from collections import defaultdict,Counter
import json
S=list(zip(*data0()[0]));P1=(Q(0),Q(1));I=(Q(1),Q(0));scales=[P1,div(I,P1)]
def diff(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def scale(a,b):return tuple(mul(x,b)for x in a)
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def bridges(J):
 out=[]
 for e in J:
  a,b=K[e];R={a};prev=set()
  while prev!=R:
   prev=set(R)
   for j in J:
    if j!=e and set(K[j])&R:R.update(K[j])
  if b not in R:out.append(e)
 return out
D=defaultdict(list)
for i,j in product(range(30),repeat=2):
 if i!=j:D[diff(S[j],S[i])].append((i,j))
print('unscaled golden repeated difference blocks',Counter(map(len,D.values())),flush=True)
J=set();C=set();Q0=Counter()
for block in D.values():
 for X in combinations(block,3):
  Q,Q1=tuple(map(tuple,zip(*X)));U=set(Q+Q1)
  if len(U)!=6:continue
  for sc in scales:
   L=[scale(s,sc)for s in S];V={x:i for i,x in enumerate(L)}
   for k in range(30):
    if k in U:continue
    e=diff(L[k],S[Q[0]]);Q2=tuple(V.get(plus(S[j],e),-1)for j in Q)
    if -1 in Q2 or len(U|set(Q2))!=9:continue
    G=tuple(sorted(U|set(Q2)));J.add(G);Q0[len(bridges(G))]+=1
    if not bridges(G):C.add(G)
print('golden receiver sets',len(J),'pure K6 subsets',len(C),'ordered listings by bridge count',dict(Q0),flush=True)
(P/'t11_grid33_golden_9_sets.json').write_text(json.dumps(dict(all=sorted(J),pure=sorted(C)),separators=(',',':'))+'\n')
