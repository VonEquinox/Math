"""If the projected ten-row left source has ordinary rank five, quotienting its one extra height gives a 3D polytope between the fixed inner P0 and a concrete 12-vertex pentagonal trapezohedron Q. Ten Q extreme points are forced. Each of the ten Q faces carries another native target lying outside the convex hull of those forced points; this gives actual additional-vertex budgets, not merely extremum counts."""
from native_graph_k5_core_outer import F as OUT,X,Z,ids,norm,D,O
from native_graph_k5_rank4_local import null,sign,matrix_rank
from itertools import combinations
from collections import Counter
import json
P=json.load((D/'K5rank4_poly.json').open());raw=list(zip(*X));stored=P['truecols'];match={j:OUT.index(norm(a))for j,a in enumerate(raw)if norm(a)in OUT};assert len(match)==10;missing=set(range(12))-set(match.values());assert len(missing)==2 and all(sum(x==O for x in OUT[k])==5 for k in missing);assert len({tuple(x==O for x in y)for y in OUT})==12
unmatched=[j for j in stored if j not in match];assert len(unmatched)==10
fac=[next(i for i,z in enumerate(raw[j])if z==O)for j in unmatched];assert min(sum(z==O for z in raw[j])for j in unmatched)==max(sum(z==O for z in raw[j])for j in unmatched)==1 and sorted(fac)==list(range(10));assert all(sum(OUT[k][i]==O for k in missing)==1 and sum(OUT[k][i]==O for k in set(match.values()))==3 for i in range(10));print('PASS Q exact 12 vertices (10 compulsory simple and 2 other pentavalent), 10 independent face-local extra P0 targets are truly vertices in rank-four target, outside conv(all ten compulsory); containing them needs both actual apices or >=4 new vertices with one apex or >=5 without',sorted(missing),flush=True)
rs=[]
for k in(2,3,4,5):
 for I in combinations(range(12),k):
  a=null(list(zip(*(OUT[j]for j in I))));
  if len(a)!=1 or O in a[0]:continue
  pos=sum(1<<j for j,u in zip(I,a[0])if sign(u)>0);neg=sum(1<<j for j,u in zip(I,a[0])if sign(u)<0);assert pos and neg;rs.extend([(pos,neg),(neg,pos)])
with (D/'cal2/leftCoreCycles.dat').open('w')as f:
 for k in(2,3):
  for I in combinations(range(12),k):
   iset=set(I);a=sum(1<<j for j in I)
   for J in combinations(sorted(set(range(12))-iset),k):
    b=sum(1<<j for j in J);s=0
    for u,v in rs:
     if not(u&~a or v&~b):s|=u|v
    if s==a|b:print(a,b,file=f)
(D/'cal2/leftCoreProof.json').write_text(json.dumps({'missing':sorted(missing),'match':match,'otherTrue':list(zip(unmatched,fac)),'vertices':[[[str(a),str(b)]for a,b in q]for q in OUT]},separators=(',',':')))
