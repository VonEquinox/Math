"""Literal Q(phi) five-native-vertex coplanarity, K6 class flows, atlas C4 saturation."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
import json
P=Path(__file__).resolve().parent
root=P
while not (root/'verified_math_archive').is_dir():root=root.parent
AR=root/'verified_math_archive/research/open-problems-2026-11/ico/replay'
D=json.loads((AR/'ico_mining/ico_exact.json').read_text())
K=json.loads((AR/'ico_astra/ten_nine/k6Native.json').read_text())['edge']
AT=json.loads((P.parent.parent/'after_resume/rank5_all_real_graph_zeros.json').read_text())
zero=(0,0)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def mul(a,b):
 x,y=a;u,v=b
 return x*u+y*v,x*v+y*u+y*v
def d(a,b):return tuple(sub(p,q)for p,q in zip(a,b))
def dot(a,b):
 s=zero
 for p,q in zip(a,b):s=add(s,mul(p,q))
 return s
def cross(a,b):
 return tuple(sub(mul(a[i-2],b[i-1]),mul(a[i-1],b[i-2]))for i in range(3))
V=[[tuple(p)for p in a]for a in D['vertices']]
def span(J):
 i,j,k=J
 N=cross(d(V[j],V[i]),d(V[k],V[i]))
 assert any(n!=zero for n in N)
 return tuple(r for r in range(30)if dot(N,d(V[r],V[i]))==zero)
P5=set()
for U in combinations(range(30),3):
 W=span(U)
 if len(W)>=5:P5.update(combinations(W,5))

def nobridge(J):
 for j in J:
  x,y=K[j];S={x};t=0
  while len(S)>t:
   t=len(S)
   for i in J:
    if j!=i and S.intersection(K[i]):S.update(K[i])
  if y not in S:return False
 return True
C={J for J in P5 if nobridge(J)}
F={tuple(sorted(x))for x in D['facets']if len(x)==5}
print('literal native coplanar five-sets',len(P5),'no-bridge five-sets',len(C),
      'pentagons equal?',C==F,'empty non-facet?',not C-F,flush=True)
print('all non-facet co-flow-free compatible 5-sets',sorted(C-F),flush=True)

rev=[(i,j)for i,j in combinations(range(30),2)if K[i]==K[j][::-1]]
base=Counter(); cycle=set(); phen=Counter();r0=0;sz=Counter()
for E,Z,M in AT:
 w=min(m[-1]for m in M);sz[w]+=1
 D=defaultdict(dict)
 for j,(a,b) in enumerate(E):D[a][b]=j;D[b][a]=j
 for i,j in rev:base[w,bool(set(E[i])&set(E[j]))]+=1
 for a,b in combinations(sorted(D),2):
  for c,d in combinations(sorted(set(D[a])&set(D[b])),2):
   if (a,b)>(c,d):continue
   J=(D[a][c],D[a][d],D[b][c],D[b][d])
   deg=Counter(i for j in J for i in K[j]); assert sorted(deg.values())==[1,1,2,2,2]
   end={i for i,t in deg.items()if t==1}
   for v in (a,b,c,d):
    r0+=1
    for j in D[v].values():
     if set(K[j])==end:
      T=tuple(sorted((*J,j)));assert nobridge(T)
      cycle.add(T);phen[w]+=1
print('reverse target arc pairs',len(rev),'graphs by width',dict(sz),
      'any atlas endpoint intersection by width',dict(base),flush=True)
print('C4 with 5th edge through b',r0,'native coflow-free options by width',
      dict(phen),'distinct literal 5-sets',len(cycle),'exactly pentagonal facets?',cycle==F,flush=True)
