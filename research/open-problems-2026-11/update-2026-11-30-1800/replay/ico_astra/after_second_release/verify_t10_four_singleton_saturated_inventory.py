"""Independent necessary geometry all W20 saturated physical inventories.
No H3 reduction, no circuit assignment or raw-domain testing.
Dominates all case charts with dense short capacities <= (4,4,3) sorted."""
from replay_common import *
import json
Q=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
W=[tuple(tuple(z)for z in g)for g,k,t in Q if t[0][-1]==20]
W=sorted(set(W));assert 10<=len(W)<=12
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
V0=ref(S[::-1])[0];V=[tuple(s[i]for i in reversed(V0))for s in S]
U={normalized(ker([V[k]for k in t])[0])for t in combinations(range(30),3)}
Tri=set(combinations(range(30),3));P={3:Tri,4:set(),5:set()}
for a in U:
 C=[k for k,v in enumerate(V)if dot(v,a)==O]
 for x in (4,5):
  if len(C)>=x:P[x].update(combinations(C,x))
def comp(F,z):
 M=list(range(6))
 def find(x):
  while x!=M[x]:x=M[x]
  return x
 for i in F:
  if i==z:continue
  a,b=K[i];M[find(a)]=find(b)
 a,b=K[z];return find(a)==find(b)
T={}
for c in range(30):
 L=[]
 for C in P.values():
  for J in C:
   if c in J:continue
   F=(*J,c)
   if not all(comp(F,k)for k in F):continue
   L.append((J,mask(J),len(J)))
 T[c]=L
F0=Counter();remain=[]
for E in W:
 sites=sorted({a for e in E for a in e});cnt=Counter(v for e in E for v in e)
 I={i for i in cnt if cnt[i]>=2};assert len(I)==14
 S0=set(combinations(sorted(I),13))
 # Independently ensure configuration bound forces all 14 actual shared endpoints.
 IS=tuple(sorted(I))
 mx=[]
 for r in range(14):
  m=max((sum(set(e)<=set(u)for e in E)-r for u in combinations(IS,r)),default=-99)
  mx.append(m)
 assert max(mx)==8 and sum(set(e)<=I for e in E)-len(I)==10
 C0=[set(x) if set(x)<=I else {-(i+1)} for i,x in enumerate(E)]
 def square(J,b):
  for C in combinations(J,4):
   d=Counter(p for j in C for p in E[j])
   if len(d)!=4 or set(d.values())!={2} or b not in d:continue
   if all(b in E[k]for k in J if k not in C):return True
  return False
 for b in sorted(I):
  for c in range(30):
   if len(C0[c]-{b})>1:continue
   cand=[[],[]]
   for J,f,k in T[c]:
    N=len(set.union(*(C0[j]for j in J))-{b})
    for r in (3,4):
     if k>r+1 or N>r:continue
     if k>r and not square(J,b):continue
     cand[r-3].append((k,f))
   if not cand[0]or not cand[1]:continue
   a=max(k for k,f in cand[0]);b0=max(k for k,f in cand[1])
   if a+2*b0<10:continue
   F0['individual group capacities pass']+=1
   for d,g in cand[0]:
    for k,h in cand[1]:
     if g&h or d+k+b0<10:continue
     for l,j in cand[1]:
      if (g|h)&j or d+k+l<10:continue
      C=g|h|j|(1<<c)
      if {v for x in bits(C)for v in K[x]}!=set(range(6)):continue
      remain.append((c,g,h,j))
      F0['whole set local count passes']+=1
print('literal graph records and all 14 b roots; no orbit pruning',dict(F0),'remaining',len(remain),flush=True)
assert not remain
print('PASS completely exclude exact W20 inventory for any original max ordered short capacities 4,4,3 and small1')
