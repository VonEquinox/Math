"""No four-dimensional 9-source primal or polar outer for the unique real rank-four five-node residual. Requires the rank-four intrinsic reconstruction (verify_native_k5_rank4_polytope.py). The codimension-one cap for nine pointers is floor 9^2/4=20; equality forces a 4x5 complete sign grid. Every 2x2 of section vertices spans a plane, even for skew source edges, since four source endpoints span at most dimension3 and are not all in the section."""
from pathlib import Path
from itertools import combinations,product
from collections import Counter,defaultdict
import json
from residual_screen import *
p=Path(__file__).resolve().parent;t=p/'nativeGraph';X=json.load((t/'K5rank4_poly.json').open());S=[[tuple(x)for x in w]for w in X['matrix']];B=[]
for v in S:
 if not B or matrix_rank(B+[v])>len(B):B.append(v)
assert len(B)==4;P=list(zip(*B));n=len(P);E=list(combinations(range(n),2));en={e:i for i,e in enumerate(E)};qu=set();A=[0]*len(E)
for I in combinations(range(n),4):
 if matrix_rank([P[i]for i in I])==4:continue
 qu.add(I);a,b,c,d=I
 for i,j,u,v in ((a,b,c,d),(a,c,b,d),(a,d,b,c)):
  x=en[i,j];y=en[u,v];A[x]|=1<<y;A[y]|=1<<x
rows=defaultdict(list);cnt=[0,0]
def f(U,L):
 if len(L)==5:
  ee=[E[i]for i in L];assert ee[0][0]==0;cnt[0]+=1
  for s in product((0,1),repeat=4):
   q=sorted([ee[0]]+[e[::-1]if v else e for e,v in zip(ee[1:],s)]);rows[tuple(a for a,b in q)].append(tuple(b for a,b in q));cnt[1]+=1
  return
 while U.bit_count()>=5-len(L):
  k=U&-U;U^=k;j=k.bit_length()-1;f(U&A[j],L+[j])
for j in range(1,n):
 w=en[0,j];f(A[w],[w])
tests=0;good=0;allgrid=set();triangles=0;smax=2
for r,L in rows.items():
 D=[0]*len(L);T=[sum(1<<j for j in r)for r in L];assert len(L)==len(set(L))
 for i,j in combinations(range(len(L)),2):
  if T[i]&T[j]:continue
  tests+=1
  if all(tuple(sorted((L[i][a],L[i][b],L[j][a],L[j][b])))in qu for a,b in combinations(range(5),2)):
   D[i]|=1<<j;D[j]|=1<<i;good+=1;smax=max(smax,3)
 for i,j in combinations(range(len(L)),2):
  if D[i]>>j&1:
   for z in range(j+1,len(L)):
    if D[i]&D[j]&(1<<z):triangles+=1;allgrid.add((r,*sorted([L[i],L[j],L[z]])))
print('rank4 physical 20-point complete section grid all: coplanar quadruples',len(qu),'root 0 five-pair cliques/oriented counting',cnt,'base sets',len(rows),'compatible-disjoint row pairing',good,'of',tests,'4x5 grid completions',triangles,'max rows upper',smax,flush=True)
(t/'K5rank4GridCandidates.json').write_text(json.dumps(sorted(allgrid)));print('PASS exact exhaustive 4×5 candidate grids, genuine positivity NOT yet checked',len(allgrid),flush=True)
