"""Independent width28 terminal: choose all true balance planes first,
then all actual short supports simultaneously. Uses SymPy integer-domain rank."""
from t10_rank3_m7_raw import P,A,ALL,RALL
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
import json
@lru_cache(None)
def rank(R,S):
 I=[i for i in range(32)if R>>i&1]
 J=[j for j in range(30)if S>>j&1]
 return DomainMatrix.from_Matrix(Matrix([[A[j][i]for i in I]for j in J])).rank() if I and J else 0
def works(R,S): return rank(R,S)<rank(R,ALL)
def bits(I): return sum(1<<j for j in set(I))
F=Counter()
for w,E,X,Y,b,Pg,z,Z in json.loads((P/'t10_rank3_w28_m9_raw.json').read_text()):
 a,planes,rows,on=z
 S=ALL^bits(Y);pg={};r={i:RALL^Z[i]for i in X};m=len(Pg)
 marks=[i for i in X if i not in Pg and i!=b]
 raw=[];aa=[];base=[]
 for x,g in enumerate(a):
  J=[Pg[k]for k in g]
  U=RALL
  for j in J:U&=r[j];pg[j]=x
  raw.extend([U,*(r[j]for j in J)]);aa.extend([x]*(1+len(g)))
  base.append(S|bits(e for e in Y if set(E[e])&set(J)))
 pure=10-len(aa)
 assert (m,pure) in ((3,5),(4,3))
 def parts(n,k=1):return [()] if not n else [(x,*p)for x in range(k,n+1)for p in parts(n-x,x)]
 for ps in parts(pure):
  C=Counter(aa+ [len(a)+k for k,n in enumerate(ps)for _ in range(n)])
  if max(C[x]+C[y]for x,y in combinations(C,2))>5:continue
  A0=aa+[i for i,t in C.items() if i>=len(a) for _ in range(t)]
  R0=raw+[RALL]*pure
  V0=base+[S]*len(ps)
  Q=[set(t)for t in on]
  B0=[set(e for e in Y if any(marks[j]in E[e]for j in g))for g in planes]
  pmap={j:i for i,g in enumerate(planes)for j in g}
  for H,W in zip(Q,B0):
   for i in H:V0[i]|=bits(W)
  if any(not works(R0[i],V0[A0[i]])for i in range(10)):
   F[m,'mandatory mixed kernels already zero']+=1;continue
  local=[]
  for j,v in enumerate(marks):
   p=pmap[j]
   some=[]
   for tri in combinations(range(10),3):
    d=set(A0[i]for i in tri)
    if len(d)<3:continue
    g=d|Q[p]
    if sum(C[i] for i in g)>5 or any(len(g&h)>1 for k,h in enumerate(Q)if k!=p):continue
    E0=set(B0[p])
    E0|={e for e in Y if all(v in pg for v in E[e]) and len({pg[v]for v in E[e]})==2 and {pg[v]for v in E[e]}<=g}
    if all(works(R0[i]&(r[v] if i in tri else RALL),V0[A0[i]]|(bits(E0)if A0[i] in g else 0))for i in range(10)):
     some.append(tri)
   local.append(some)
  if not all(local):
   F[m,'single local triple impossible']+=1;continue
  z0=[]
  for H0,group in zip(Q,planes):
   zs=[]
   for k in range(1,6):
    for a0 in combinations(C,k):
     aa0=frozenset(a0)
     if not H0<=aa0 or sum(C[i]for i in aa0)>5:continue
     if all(any({A0[i]for i in t}<=aa0 for t in local[j])for j in group):zs.append(aa0)
   z0.append(zs)
  def pq0(a0):
   if len(a0)==len(planes):yield a0
   else:
    for a1 in z0[len(a0)]:
     if all(len(a1&b1)<=1 for b1 in a0):yield from pq0(a0+[a1])
  for V in pq0([]):
   dd=V0[:]
   for v,e in zip(V,B0):
    active=set(e)|{j for j in Y if all(w in pg for w in E[j]) and len({pg[w]for w in E[j]})==2 and {pg[w]for w in E[j]}<=v}
    for a0 in v:dd[a0]|=bits(active)
   if not all(works(R0[i],dd[A0[i]])for i in range(10)):continue
   qq=[tuple(t for t in l if {A0[i]for i in t}<=V[pmap[j]] and all(works(R0[i]&r[marks[j]],dd[A0[i]])for i in t))for j,l in enumerate(local)]
   if not all(qq):continue
   F[m,'all planes intact before concrete original slots']+=1
   for ts in product(*qq):
    if len(set(ts))!=len(ts):continue
    rr=R0[:]
    for j,t in enumerate(ts):
     for i in t:rr[i]&=r[marks[j]]
    F[m,'actual full candidate considered']+=1
    if all(works(rr[i],dd[A0[i]])for i in range(10)):raise AssertionError((w,E,X,Y,b,Pg,z,Z,ts))

  F[m,'literal simultaneous support rank killed remaining']+=1
print('PASS width28 M9 independent whole-chart necessary test over true raw roles',dict(F),flush=True)
