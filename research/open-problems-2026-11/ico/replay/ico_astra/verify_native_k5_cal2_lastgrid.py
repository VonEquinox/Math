"""Independent enumeration of all true eight physical hits on at most six opposed source slots and cold reconstruction of the final 12 unit-cell certificate. Independently computes the exact positive circuit tests for all actual row subsets and uses direct 8! orders, not the source C++ DFS."""
from pathlib import Path
from itertools import permutations,combinations
from fractions import Fraction
src=(Path(__file__).resolve().parent/'verify_native_k5_cal1_quota.py').read_text();exec(src[:src.index('A,R0=gen')]);G=447;qF=[j for j in range(10)if G>>j&1];rem=[j for j in range(10)if not G>>j&1];rr=[S[i]for i in fx];cr=[]
for sz in range(2,6):
 for ij in combinations(qF,sz):
  vv=null(list(zip(*(rr[j]for j in ij))));
  if len(vv)!=1 or O in vv[0]:continue
  a=sum(1<<j for j,v in zip(ij,vv[0])if sign(v)>0);b=sum(1<<j for j,v in zip(ij,vv[0])if sign(v)<0);cr.extend([(a,b),(b,a)])
D={}
def check(a,b):
 if(a,b)not in D:
  un=0
  for x,y in cr:
   if not(x&~a or y&~b):un|=x|y
  D[a,b]=un==(a|b)
 return D[a,b]
rec=[]
for a,b in[(2,4),(3,3)]:
 n=8;P=[divmod(e,b)for e in range(n)];cys=[]
 for kk in (4,6):
  for edges in combinations(range(n),kk):
   deg={j:0 for j in range(a+b)}
   for e in edges:rc,cc=P[e];deg[rc]+=1;deg[a+cc]+=1
   if any(v not in(0,2)for v in deg.values()):continue
   for po in combinations(edges,kk//2):
    if len({P[j][0]for j in po})!=len(po)or len({P[j][1]for j in po})!=len(po):continue
    if po[0]!=edges[0]:continue
    cys.append((po,tuple(j for j in edges if j not in po)));break
 X=[]
 for v in permutations(qF):
  if all(check(sum(1<<v[e]for e in u),sum(1<<v[e]for e in w))for u,w in cys):X.append(v)
 print('independent complete',a,b,'ordered assignments',len(X),flush=True)
 if a==3:assert not X
 else:assert len(X)==48;rec=X
ca={min(tuple(q[i*4+j]for i in u for j in v)for u in permutations(range(2))for v in permutations(range(4)))for q in rec};assert len(ca)==1;v,=ca;Frows=[[v[i*4+j]for j in range(4)]for i in range(2)]+[[v[j],v[4+j]]for j in range(4)]+[rem,[rem[0]],[rem[1]]];Q=json.load((t/'cal2/full10LastQuota.json').open());assert Q['groupsFX']==Frows;Caps=[];L=[]
for W in [G,1023^G]:
 allow=aa^sum(1<<i for j,i in enumerate(fx)if not W>>j&1);ls,R=gen(sum([AA[j]for j in reversed(range(10))if W>>j&1],[]),allow);L.append(R)
groups=[]
for k,u in enumerate(Frows):
 rs=L[0 if k<6 else 1];required=sum(1<<fx[j]for j in u);groups.append({r for r in rs if not required&~r[0]})
assert [len(q)for q in groups]==Q['counts'];load={r:0 for u in groups for r in u};target=0
for w,need,(i,j)in Q['w']:
 assert w==100000 and need==1 and S[i][j]!=O and not any(a>>i&b>>j&1 for a,b in hs);target+=w
 for a,b in load:load[a,b]+=w*(a>>i&b>>j&1)
cap=[max(load[r]for r in u)for u in groups];assert cap==Q['limits']and sum(cap)==1000000 and target==1200000;print('PASS final unique physical K2,4 by K1,2: twelve genuine cells exceed sum of 9 independently optimized supplier capacities (10); no aggregate-phase assumption even needed.',flush=True)
