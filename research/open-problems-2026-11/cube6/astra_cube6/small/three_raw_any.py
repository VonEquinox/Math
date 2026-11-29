"""Literal 3D raw (not maximized) 14-plane sevenfold covers; empty traces allowed.
Completeness by exact rational trace-closure and enumerating every allowed shrinking
of all maximizing extensions. Coordinate order: four singleton cuts, then the first
three pair bipartitions (01,02,03)."""
import sympy as sp,itertools,collections,sys
from local_three import reconstruct,E
V=[1<<i for i in range(4)]+[1|(1<<j) for j in (1,2,3)];X=[[(int(((15^b) if b&1 else b)>>(i+1))&1) for i in range(3)]for b in V]
def solve(v):
 if not v:return True
 A=sp.Matrix([X[i] for i in v]);return A.rank()==A.row_join(sp.ones(len(v),1)).rank()
def exact(M):
 S=[i for i in range(7) if M>>i&1]
 if not solve(S):return False
 if not S:return True
 A=sp.Matrix([X[i] for i in S]);r=A.rank()
 return not any(solve(S+[i]) and sp.Matrix([X[j] for j in S+[i]]).rank()==r for i in range(7) if i not in S)
raw=[m for m in range(128) if exact(m)];mx=[sum(1<<i for i in range(4) if i!=j) for j in range(4)]+[sum(1<<i for i,v in enumerate(V) if (v>>a^v>>b)&1) for a,b in E]+[112];assert {m for m in raw if not any(n!=m and not m&~n for n in raw)}==set(mx)
M=int(sys.argv[1]);K=int(sys.argv[3]) if len(sys.argv)>3 else 7;allsets=set();ct=collections.Counter()
for k,c in enumerate(reconstruct(K,M)):
 o=list(j for j,n in enumerate(c) for _ in range(n));o.sort();ex=[sum(mx[j]>>i&1 for j in o)-K for i in range(7)];S=[];eligible=[m for m in raw if m>=0]
 def run(h):
  if h==M:allsets.add(tuple(sorted(S)));return
  p=mx[o[h]];forced=sum(1<<i for i in range(7) if (p>>i)&1 and ex[i]==0);mn=S[-1] if h and o[h]==o[h-1] else -1
  for m in eligible:
   if m<mn or m&~p or m&forced!=forced:continue
   d=[i for i in range(7) if (p^m)>>i&1]
   for i in d:ex[i]-=1
   S.append(m);run(h+1);S.pop()
   for i in d:ex[i]+=1
 run(0)
for z in allsets:ct[(sum(v!=0 for v in z),sum(v not in mx for v in z))]+=1
print('raw',len(raw),'maximal',len(mx),'maximalized templates',k+1,'distinct actual templates sizes',len(allsets),'occupancy distributions',dict(sorted(ct.items())),flush=True)
f=open(sys.argv[2],'w');print(len(raw),len(allsets),file=f);print(*raw,file=f);rc={m:i for i,m in enumerate(raw)}
for z in sorted(allsets):
 c=collections.Counter(z)
 for v,n in c.items():print(rc[v],n,end=' ',file=f)
 print(-1,file=f)
