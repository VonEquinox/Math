"""Full valid intrinsic-mother and physical ambient inequalities on all native points + compulsory endpoint rays. Searches for an independent selected submatrix/zero-cross witness, not treating any optional vertex as actual."""
from polar_b19_intrinsic_mother import mother,dot
from polar_cutgraph_budget import inf,h
from polar_balanced15_polytope import SS,O,div,sign
from itertools import combinations
from pathlib import Path
from collections import Counter
from functools import lru_cache
import sys,json,subprocess
@lru_cache(None)
def matrices(k):
 V,E,inc,perm=inf(k);piv,F=mother(k);allpts=list(V)+[list(a)for a in zip(*SS)];phys=list(map(list,zip(*allpts)));mo=[[dot(f,[v[i]for i in piv])for v in allpts]for f in F];assert all(sign(v)>=0 for rr in phys+mo for v in rr)
 def pk(r):
  q=next(x for x in r if x!=O);return tuple(div(x,q)for x in r)
 A={pk(r)for r in phys};B={pk(r)for r in mo};print('native cut',k,'physical row reps',len(A),'mother row reps',len(B),'total non-proportional',len(A|B),'on all inner native points + all mother rays',len(allpts),flush=True);return list(sorted(A|B)),len(V)
def sub(k,r,graph=True):
 S,n=matrices(k);C=[i for i in range(n)if not(r>>i&1)]+list(range(n,n+32));B=[[q[i]for i in C]for q in S];P=[(i,j)for i,rr in enumerate(B)for j,t in enumerate(rr)if t!=O]
 def zerom(q):return sum(1<<i for i,x in enumerate(q)if x==O)
 R={};C0={}
 for i,rr in enumerate(B):R.setdefault(zerom(rr),i)
 for j,v in enumerate(zip(*B)):C0.setdefault(zerom(v),j)
 P=[(i,j)for i,j in P if i in R.values()and j in C0.values()];assert len(P)<4096;print('ambient+mother versus mandated endpoints and ALL actual native points',k,r,'size',len(B),len(B[0]),'zero-pattern representatives',len(R),len(C0),'nonzero cells considered',len(P),flush=True)
 if not graph:return B
 bit=[sum(1<<j for j,x in enumerate(b)if x==O)for b in B];ed=[[q for q,(a,b)in enumerate(P[:t])if bit[i]>>b&1 or bit[a]>>j&1]for t,(i,j)in enumerate(P)];str0=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[i,len(q),*q]))for i,q in enumerate(ed));z=subprocess.run(['/tmp/ico_augfool','12','4000000'],input=str0,text=True,capture_output=True,check=True).stdout.split();A=[P[int(v)]for v in z[3:]];assert all(bit[i]>>v&1 or bit[u]>>j&1 for(i,j),(u,v)in combinations(A,2));print('certified signed native anchor',z[:3],A,flush=True);ff=h/f'polar_aug_fool_{k}_{r}.json';ff.write_text(json.dumps(A)+'\n');return B,A
if __name__=='__main__':
 for k,r in[(2,560),(3,16387),(2,2720),(3,16390),(2,49312),(2,49696),(2,49792)]:sub(k,r)
