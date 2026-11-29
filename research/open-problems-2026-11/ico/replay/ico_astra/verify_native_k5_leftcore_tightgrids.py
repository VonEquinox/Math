"""Independent direct Q(phi) scan on the actual left-projection outer cone. Shows that a 2-by-5 native grid and a 3-by-3 native grid are both impossible, without relying on the general C++ chart search. All native 2-by-2 dependencies are reconstructed from exact row equations, requiring strictly positive alternating homogeneous coefficients. A graph clique search and a row-by-row triple enumeration are independent of the signed-subset graph enumerator."""
from itertools import combinations,permutations
from native_graph_k5_rank4_local import null,sign,O,matrix_rank
from pathlib import Path
from fractions import Fraction as F
import json
D=Path(__file__).resolve().parent/'nativeGraph';A=json.load((D/'cal2/leftCoreProof.json').open());V=[[tuple(map(F,q))for q in r]for r in A['vertices']];assert len(V)==12 and matrix_rank(V)==4;O4=set()
for G in combinations(range(12),4):
 R=null(list(zip(*(V[i]for i in G))))
 if not R:continue
 assert len(R)==1 and all(c!=O for c in R[0]);a=tuple(i for i,c in zip(G,R[0])if sign(c)>0);b=tuple(i for i,c in zip(G,R[0])if sign(c)<0);assert len(a)==len(b)==2;O4.add((a,b));O4.add((b,a))
def good(x,y,z,w):return ((min(x,w),max(x,w)),(min(y,z),max(y,z)))in O4
I=list(permutations(range(12),2));E=[sum(1<<j for j,(c,d)in enumerate(I)if i<j and len({a,b,c,d})==4 and good(a,c,b,d))for i,(a,b)in enumerate(I)];cnt={3:0,4:0,5:0}
def dfs(k,v):
 if k>=3:cnt[k]+=1
 if k==5:return
 while v:
  n=v&-v;v^=n;dfs(k+1,v&E[n.bit_length()-1]);
dfs(0,(1<<len(I))-1);assert cnt[5]==0;print('PASS independent Q physical exterior paired secants: 2x4 oriented sets',cnt[4],'but NO 2x5. In particular no way of 11 hits on 2x6.',flush=True)
T=list(permutations(range(12),3));S={u:[]for u in T};anz=0
for a in combinations(range(12),3):
 cand=[]
 for b in permutations([j for j in range(12)if j not in a],3):
  if all(good(a[i],a[j],b[i],b[j])for i,j in combinations(range(3),2)):cand.append(b)
 for b,c in combinations(cand,2):
  if set(b).isdisjoint(c) and all(good(b[i],b[j],c[i],c[j])for i,j in combinations(range(3),2)):anz+=1
assert anz==0;print('PASS independent three complete native rows: no 3x3 chart even using only the 2x2 strict projective conditions.',flush=True)
