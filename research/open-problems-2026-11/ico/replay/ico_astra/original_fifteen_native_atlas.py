"""4D true three-section, N=15: after >=4 common vertices and no native K3,5, only K5,6 with four disjoint missing entries. An actual partial array has two fully native columns; inspect every possible directed native pole normalizing their five row labels, and then all four necessitated extra columns (each misses a different row). Do not assume a common Euclidean direction for the exchanges, and permit all exterior or ideal centers."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
h=Path(__file__).resolve().parent
def go():
 f=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,nn=map(int,next(f).split());L=[]
 for i in range(n):
  a=list(map(int,next(f).split()));p=a[5:]
  for mask in a[3:5]:
   d={j:t for j,t in enumerate(p)if t>=0 and mask>>j&1};assert len(d)==a[1]and len(set(d.values()))==len(d);L.append(d)
 assert len(L)==514;graph={k:defaultdict(set)for k in(3,4,5)}
 for q in L:
  for k,D in graph.items():
   for u in combinations(sorted(q),k):D[u].add(tuple(q[i]for i in u))
 def valid(x,y):
  p=sorted(range(len(x)),key=x.__getitem__);a=tuple(x[i]for i in p);b=tuple(y[i]for i in p);return b in graph[len(a)].get(a,())
 def mk(A,B,i0):
  I=[i for i in range(5)if i!=i0];aa=tuple(A[i]for i in I);bb=tuple(B[i]for i in I)
  for c in graph[4][aa]:
   if set(c)&(set(A)|set(B))or not valid(bb,c):continue
   cc=[-1]*5
   for i,z in zip(I,c):cc[i]=z
   yield tuple(cc)
 z=Counter();N=0;anyw=[]
 for A,targets in graph[5].items():
  for B in targets:
   assert not set(A)&set(B);N+=1;K=[list(mk(A,B,i))for i in range(5)];cap=sum(bool(t)for t in K);z[cap]+=1
   if cap<4:continue
   for J in combinations([i for i,t in enumerate(K)if t],4):
    def dfs(cs,seen):
     if len(cs)==4:anyw.append((A,B,cs));return
     for x in K[J[len(cs)]]:
      if any(t in seen for t in x if t>=0):continue
      yes=True
      for y in cs:
       ix=[i for i in range(5)if x[i]>=0 and y[i]>=0];assert len(ix)==3
       if not valid(tuple(y[i]for i in ix),tuple(x[i]for i in ix)):yes=False;break
      if yes:dfs(cs+[x],seen|{t for t in x if t>=0})
    dfs([],set(A)|set(B))
 print('all directed full five-row comparison arrays',N,'#possible distinct omission contexts before disjoint/joint check',dict(sorted(z.items())),'full partial 5x6 candidates',len(anyw),flush=True)
 assert not anyw
 print('PASS K5,6 minus a size-four matching impossible on native cospherical section; together with K3,5-free and four-vertex defect threshold this proves EVERY 4D outer has >=16 vertices.',flush=True)
if __name__=='__main__':go()
