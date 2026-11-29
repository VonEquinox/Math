"""No use of truncated batch searches: verify ALL 36 w=30 endpoint graphs
in the exhaustive real atlas, exact circuit count inequality, and all
short/base assignments to the single native ten-cycle. The analytic
three-dimensional perturbation is in NATIVE_TEN_RANK3_WIDTH30_EXCLUDED.md."""
from collections import Counter
from pathlib import Path
from itertools import combinations,product
import json
P=Path(__file__).resolve().parent
a=json.loads((P/'rank5_all_real_graphs.json').read_text())
assert len(a)==103
n0=set()
yn=[]
for N in range(29,51):
 for M in range(10,N+1):
  for L in range(M+1):
   for D in range(M+1):
    for T in range(D,min(5*D,M-L)+1):
     if 4*N+9*M+L-3*T+9*D<=200:
      n0.add((N,M))
      if L>0:yn.append((N,M,L,D,T))
assert n0=={(29,10),(30,10)}
assert yn==[(29,10,1,2,9)],yn
print('verified exact all integer corridor; if a pair is needed, unique (N,M,L,P5,T5)=',yn[0],flush=True)
allcases=Counter();width30=0
for E,meta in a:
 if meta[0][-1]!=30:continue
 assert {z for _,_,z in meta}=={30};width30+=1
 E=[tuple(x)for x in E];A={}
 for i,(x,y) in enumerate(E):A.setdefault(x,set()).add(y);A.setdefault(y,set()).add(x)
 V=set(A);vol=[]
 while V:
  s={next(iter(V))};q=list(s)
  for x in q:
   t=A[x]-s;s|=t;q.extend(t)
  V-=s;vol.append((len(s),sum(len(A[x])for x in s)//2))
 assert sorted(vol)==[(2,1),(2,1),(28,28)]
 p={x:len(v)for x,v in A.items()};st=[x for x,y in p.items()if y==1]
 for x in st:
  for y in A[x]:
   p[y]-=1
   if p[y]==1:st.append(y)
 R=set(A)-set(st);assert len(R)==10 and all(len(A[t]&R)==2 for t in R)
 B=sorted(x for x,d in A.items()if len(d)>=2)
 H=Counter()
 # With 1+M=11 shapes, a cover of ≥11 actual failures must attain equality.
 # b is an actual shared endpoint; r≥1, and an induced pseudoforest
 # e=r necessarily includes the entire unique cycle.
 for k in range(1,12):
  for C in combinations(B,k):
   C=set(C);D=[j for j,e in enumerate(E)if set(e)<=C]
   assert len(D)<=len(C)
   if len(D)!=k:continue
   assert k in (10,11)and R<=C and len(C-R)<=1
   # -1 denotes the distinct one-off source, which can carry one new
   # failure. Its precise column label doesn't affect shared connections.
   j0=len(C)==10;T=D+([-1]if j0 else [])
   assert len(T)==11
   for b in C:
    for pp in [None,*sorted(C-{b}),*([-1]if j0 else [])]:
     edge={j:set()for j in T}
     for i,j in combinations(D,2):
      if (set(E[i])&set(E[j]))-{b,pp}:
       edge[i].add(j);edge[j].add(i)
     u=set(T);l=[]
     while u:
      s={next(iter(u))};q=list(s)
      for x in q:
       z=edge[x]-s;s|=z;q.extend(z)
      u-=s;l.append(len(s))
     assert len(l)<=2 if pp is None else len(l)<=3 and (len(l)!=3 or min(l)==1)
     H['no pair'if pp is None else'one pair',k,len(l)]+=1
 allcases.update(H)
assert width30==36
print('verified graph and short label census',width30,dict(allcases),flush=True)
print('PASS width-30 real rank-five balanced slope is impossible for t=10,s=3',flush=True)
