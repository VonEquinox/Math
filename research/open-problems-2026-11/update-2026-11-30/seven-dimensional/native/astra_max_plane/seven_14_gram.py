"""Exact Gram obstruction for singled-out k5/14 profile: fixed odd 3|5 separator.
Split all odd vertex choices; positive Gram rank implies each even row sign lies in the real span.
Necessary modular kernel via integer cofactors. Enumerate only raw determinant-zero vectors, and match Gram."""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from collections import Counter
import numpy as np
def run():
 P=[x for x in range(1,255)if x.bit_count()<=3 or x.bit_count()==4 and x<128]
 vec={x:np.array([1-2*(x>>j&1)for j in range(8)],dtype=np.int64)for x in P}
 # fixed odd bipartition C, and by its S3xS5 stabilizer singleton representative inside/outside C.
 C=7;U=[x for x in P if x.bit_count()==3];vs=[];even=[x for x in P if x.bit_count()in(2,4)];M=np.array([vec[x]for x in even])
 V={x:sum(1<<j for j,(a,b)in enumerate(combinations(range(8),2))if(x>>a^x>>b)&1)for x in P};B=tuple(combinations(range(8),2))
 def key(x):return sum(1<<(4*j)for j in range(28)if V[x]>>j&1)
 keys={x:key(x)for x in P}
 hits=0;checked=0;rc=Counter()
 for p in [1,8]:
  for a,b in combinations_with_replacement(U,2):
   rows=np.array([vec[x]for x in(C,p,a,b)]);W=rows.T;G=rows@W;det=round(np.linalg.det(G))
   # Compute integral orthogonal projector P0 times det, using independent rows and exakt verify.
   if not det:
    rr=[]
    for v in rows:
     tmp=np.array(rr+[v]);g=tmp@tmp.T
     if round(np.linalg.det(g))!=0:rr.append(v)
    rows=np.array(rr);W=rows.T;G=rows@W;det=round(np.linalg.det(G))
   K=np.rint(np.linalg.inv(G)*det).astype(np.int64);assert det>0 and np.array_equal(G@K,np.eye(len(rows),dtype=np.int64)*det)
   # Exact integer check certifies projector; if rank reduction dropped an independent row the test below catches.
   T=det*np.eye(8,dtype=np.int64)-W@K@rows
   assert all(not np.any(T@vec[x])for x in(C,p,a,b))
   good=[x for x,ok in zip(even,np.all(M@T==0,axis=1))if ok]
   e2=[keys[x]for x in good if x.bit_count()==2];e4=[keys[x]for x in good if x.bit_count()==4]
   rc[len(e2),len(e4)]+=1;checked+=1
   if not e2 or not e4:continue
   tar=5*keys[C]+keys[p]+keys[a]+keys[b];S={sum(y)for y in combinations_with_replacement(e2,4)}
   if any(tar-sum(y)in S for y in combinations_with_replacement(e4,4)):
    print('Feasible Gram',C,p,a,b,good);hits+=1
 print('odd representatives',checked,'possible positive Gram',hits,'size distribution',sorted(rc.items()));return hits
if __name__=='__main__':assert run()==0
