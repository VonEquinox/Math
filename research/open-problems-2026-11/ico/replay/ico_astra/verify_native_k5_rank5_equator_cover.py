"""Additional physical contacts beyond the K5 flow pattern. Five extra section vertices in the nonsymmetric rank-five pencil whenever the downward vertical ray is not nonnegative."""
from native_graph_k5_rank4_section import coord
from pathlib import Path
from collections import Counter
from itertools import combinations
from residual_screen import *
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';P=json.load((t/'K5rank4_poly.json').open());Z=json.load((t/'forced233699955_1.json').open());X=[[tuple(x)for x in row]for row in Z['S']];H=P['axes'];inc=P['hinge_rows'];fixed=[X[i]for i in P['Xrows']if i not in {q[0]for q in inc}];B=[]
for r in fixed:
 if not B or matrix_rank(B+[r])>len(B):B.append(r)
assert len(B)==4;eta=coord(B+[X[H[0]]],X[H[1]])[-1];assert eta==U;eff=P['truecols'];eq=set(range(30))-set(eff);L=[tuple(r[j]for r in fixed)for j in range(30)];D=[]
for j in sorted(eq):
 I=[i for i,v in enumerate(L[j])if v==O];assert len(I)==2;K=[k for k in eff if all(L[k][i]==O for i in I)];assert len(K)==2;z=coord([L[k]for k in K],L[j]);assert all(sign(v)>0 for v in z)
 # The projected outer edge contains these two endpoint rays, each has enough other incident independent facets to be extreme of the full four-dimensional fixed cone.
 assert all(matrix_rank([r for r in fixed if r[k]==O])==3 for k in K);dd=[sub(X[h][j],dot(z,[X[h][k]for k in K]))for h in H];assert dd[0]==dd[1] and sign(dd[0])<0;D.append(tuple(K))
assert len(set(D))==10;deg=Counter(k for v in D for k in v);assert len(deg)==10 and set(deg.values())=={2};nodes=set(deg);edges={frozenset(k)for k in D};cycles=[]
while nodes:
 v=nodes.pop();u={v};q=[v]
 while q:
  x=q.pop()
  for e in edges:
   if x in e:
    for y in e-u:u.add(y);q.append(y);nodes.discard(y)
 cycles.append(len(u))
print('PASS upward kernel normalizes both hinge heights +1 and annihilates every all-one residual row. At each of 10 equatorial targets, core fixes a distinct genuine edge between two old native projected extrema; the unique positive interpolation needs a strictly DOWNWARD extra lift. Every projected point hits at most two of these edges; their endpoints form cycles',sorted(cycles),'of degree two. Therefore when any one a_i<1 rules out that downward ray, EVERY actual intermediate body has >=(number of forced off-equator vertices)+5 vertices, not only +1.',flush=True)
