"""Exact sign-only separation in an actual original N=37 source #97, genuine-status 2047. The physical branch allows sets D[j] of actual native edges: unassigned marks are not treated as fixed. For each coordinate l, an ALONE sign pattern is allowed; for all l together, even these weakened inequalities have none. This is conditional on the branch, not an unconditional original width lower bound."""
from pathlib import Path
from collections import defaultdict
from itertools import product,combinations
import json
P=Path(__file__).resolve().parent
DOM=[48,2097152,524288,536870912,256,121941548,500546650,16384,131072,4194336,128];T=P/'nine_true_top';E=json.load((P/'ten_nine/k6Native.json').open())['edge'];assert len(E)==30 and {tuple(z)for z in E}==set((i,j)for i in range(6)for j in range(6)if i!=j)
s=next(x for x in json.load((T/'run37.json').open())if x[0]==97);i,m,n,ng,*v=s;q=v[0].split();C=list(map(int,q[2:2+n]));G=list(map(int,v[-2].split()));V=G[:11];R=G[11:];signed=list(map(int,v[-1].split()));F=(1<<11)-1;assert all(C[j].bit_count()==3 for j in range(11));so=[];signed0={}
for j in range(11):
 mask=sum(1<<t for t in {V[a]for a in range(11)if C[j]>>a&1});assert R[mask]==2;g=sum(1<<a for a,x in enumerate(V)if R[mask|1<<x]==2);p=signed0.setdefault(g,signed[j]);assert not p&g;so.append([0 if g>>l&1 else 1 if p>>l&1 else -1 for l in range(11)])
# Exhaust every sign assignment, mod global reversal, and derive the constraints afresh. A necessarily crossing term requires both signs be possible elsewhere; one term allowed to cross in both directions makes *both* presence tests tautological, safely skip.
D=[[E[i]for i in range(30)if m>>i&1]for m in DOM];cla=[[]for _ in range(11)];poses=[]
for c in range(1,32):
 for l in range(11):
  terms=[];req=False;amb=False
  for j,edges in enumerate(D):
   sig=so[j][l]
   if not sig:continue
   z={sig*((c>>a&1)-(c>>b&1))for a,b in edges};req|=0 not in z
   if {1,-1}<=z:amb=True;break
   if z-{0}:terms.append((j,(z-{0}).pop()))
  if not req or amb:continue
  q=tuple(terms);assert q;cla[l].append((c,q))
assign=[p for p in product((-1,1),repeat=11)if p[0]==1];assert len(assign)==1024
cur=set(range(len(assign)));data={};individual=[]
for l,L in enumerate(cla):
 allowed=set(range(len(assign)))
 for c,q in L:
  ok={i for i,s in enumerate(assign)if len({s[j]*t for j,t in q})==2};allowed&=ok
  k=tuple((j,t*q[0][1])for j,t in q);data.setdefault(k,(l,c,ok))
 assert allowed;individual.append(len(allowed));cur&=allowed
assert not cur
# Shortest contradictory subfamily among all two-clause contradictions, else greedily minimize; removing any member then has a witness.
keys=sorted(data,key=lambda k:(len(k),k));pair=next(([a,b]for a,b in combinations(keys,2)if not data[a][2]&data[b][2]),None);core=pair or keys.copy()
if pair is None:
 for q in list(reversed(core)):
  Z=set(range(len(assign)))
  for t in core:
   if t!=q:Z&=data[t][2]
  if not Z:core.remove(q)
print('PASS actual original nine-direction N37 source 97, exact mask 2047; 31 K6 cuts x 11 genuine source-coordinate contractions. Individual legal sign-pattern counts modulo common flip:',individual,'of',len(assign),'each; common solutions:',len(cur),'different NAE clauses:',len(data),'irredundant contradictory core:',[(data[k][0],data[k][1],k)for k in core]);
