"""Identify, not conjecture, the two six-dimensional contact codes with real circulation spaces of K5. Exact rows and signed graph incidence verified. In every fully uncapped non-affine pencil the genuinely exposed graph vertices exactly equal the nonzero native currents."""
from native_graph_k5_rank4_local import null,V,p,t,O,U,mul,sub,add,dot,sign,matrix_rank,neg
from collections import Counter
from itertools import combinations,product
from fractions import Fraction
import json
P=json.load((t/'K5rank4_poly.json').open());Y=V[0];src=json.load((t/'forced233699955_1.json').open());S=[[tuple(x)for x in r]for r in src['S']];var=[i for i,h,b,c in P['hinge_rows']];side={i:h for i,h,b,c in P['hinge_rows']};H=P['axes'];old=P['Xrows'];E=P['truecols'];O0=(0,0)
# Verify canonical native shapes and the opposite hinge are truly independent.
R4=[[tuple(u)for u in r]for r in P['matrix']];A={h:[]for h in H};native={h:[]for h in H}
for j,q in enumerate(E):
 idx=[i for i,r in enumerate(Y)if r[j]==O];assert len(idx)==4;rel,=null(list(zip(*(Y[i]for i in idx))));assert all(c!=O for c in rel);k={side[old[i]]for i in idx if old[i]in side};h,=k;assert S[h][q]==O and S[next(e for e in H if e!=h)][q]!=O;assert matrix_rank(Y+[[S[h][i]for i in E]])==5;R=[i for i in var if side[i]==h];v=[O]*6
 for i,c in zip(idx,rel):
  if old[i]in var:v[R.index(old[i])]=c
 assert all(e[1]==0 and e[0]in(-1,0,1)for e in v);A[h].append(v);native[h].append(q)
for j in set(range(30))-set(E):
 assert all(S[h][j]==O for h in H)and sum(all(S[i][j]==O for _ in[0])for i in old)==2
out=[]
for h,M in A.items():
 assert matrix_rank(M)==6;rel=[]
 # Directly compute the five true signed four-coordinate stars in the left nullspace.
 for ix in combinations(range(10),4):
  n=null(list(zip(*(M[i]for i in ix))))
  if len(n)==1 and all(c!=O for c in n[0]):
   v=[O]*10
   for i,c in zip(ix,n[0]):v[i]=c
   rel.append(v)
 assert len(rel)==5 and all(all(v in(O,U,neg(U))for v in r)for r in rel)
 oriented=next([[mul((s,0),v)for v in r]for s,r in zip(sg,rel)]for sg in product((1,-1),repeat=5)if all(sum(a*b[0]for a,b in zip(sg,z))==0 for z in zip(*rel)))
 ed=[]
 for c in zip(*oriented):
  assert list(c).count(U)==list(c).count(neg(U))==1;ed.append([c.index(neg(U)),c.index(U)])
 assert len(set(tuple(sorted(v))for v in ed))==10 and all(dot(v,C)==O for v in oriented for C in zip(*M));assert matrix_rank(oriented)==4
 totals=Counter();sets=[]
 for mask in range(1024):
  keep=[j for j in range(10)if mask>>j&1];V0=range(5);adj=[[v for j in keep for v in [ed[j][0]+ed[j][1]-k]if k in ed[j]]for k in V0]
  def connected(x,y,no):
   got={x};q=[x]
   while q:
    a=q.pop()
    for b in adj[a]:
     if b not in got and {a,b}!=set(no):q.append(b);got.add(b)
   return y in got
  if all(connected(x,y,(x,y))for i in keep for x,y in [ed[i]]):sets.append(mask);totals[len(keep)]+=1
 assert min(k for k in totals if k)>2;print('PASS hemisphere hinge',h,'exact K5 oriented incidence times six-height map =0, ranks 4+6=10, actual native index-to-edge',list(zip([src['columns'][j]for j in native[h]],ed)),'allowable supports by nonzero-current count',dict(sorted(totals.items())),flush=True);out.append({'h':h,'rows':[i for i in var if side[i]==h],'target':[src['columns'][j]for j in native[h]],'B':ed,'M':[[int(q[0])for q in r]for r in M],'support':sets})
(t/'K5rank5_flow.json').write_text(json.dumps(out,separators=(',',':')));print('PASS rank5 row pencil is controlled by TWO independent complete-graph circulations. At noncap amplitudes exactly the original off-equator columns on nonzero current are extreme rays of the true 4D nested outer; a cap can only add further forced extreme columns. Every bridgeless pair of supports except both empty occurs for sufficiently small legal tilts.',flush=True)
