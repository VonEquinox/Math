"""Find disjoint quotas by exact incidence; numerical/sampling not part of correctness."""
from refined_cnf import *
from math import comb
from itertools import combinations
from functools import lru_cache

def run(S,limit,orig=True):
 P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O];idx={p:i for i,p in enumerate(P)};n=len(P);t=time.monotonic();
 nz=[sum(1<<h for h,(a,b) in enumerate(P) if S[i][b]==O or S[a][j]==O) for i,j in P]
 bi=[0]*n;ors=0
 for u,(i,j) in enumerate(P):
  for h in range(u):
   a,b=P[h];
   if nz[u]>>h&1 or i==a or j==b:continue
   if sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0:bi[u]|=1<<h;bi[h]|=1<<u
 def bits(x):
  while x:q=x&-x;x-=q;yield q.bit_length()-1
 pts=list(range(n))
 if orig:
  from reflection_search import G
  rem=set(pts);pts=[]
  while rem:
   u=min(rem);pts.append(u);i,j=P[u];rem-={idx[g[i],g[32+j]] for g in G}
 best=0;bestv=[];nodes=0
 # Generate pairs adjacent to current candidate, or an ordinary singleton. By sorting first groups by degree,
 # strong candidates are reached early. Branch-count/time limit has no bearing on verified witnesses.
 @lru_cache(maxsize=300000)
 def color(nn):
  w=nn;nb=0
  while w:
   x=w;D=[]
   while x:
    y=x&-x;u=y.bit_length()-1;D.append(u);x^=y;w^=y;x&=~nz[u]
   v=sum(1<<z for z in D);nb+=1+any(v&bi[z] for z in D)
  return nb
 def f(w,active,upper=None):
  nonlocal nodes,best,bestv
  nodes+=1;score=sum(len(e) for e in active)
  if score>best:
   best=score;bestv=[tuple(P[x] for x in z) for z in active];print('best',best,'nodes',nodes,'groups',bestv,flush=True)
  if nodes%3000==0 and time.monotonic()-t>limit:raise TimeoutError()
  if score+(upper if upper is not None else color(w))<=best:return
  while w:
   if score+color(w)<=best:return
   # Vertex choice: high possible centrality for expanding support.
   cand=sorted(bits(w), key=lambda z:((w&nz[z]).bit_count(),(w&bi[z]).bit_count(),z),reverse=True)
   u=cand[0];w^=1<<u;a=w&nz[u]
   options=[(color(a)+1,(u,),a)]
   for z in bits(w&bi[u]):
    v=a&nz[z];h=color(v)+2
    if score+h>best:options.append((h,(u,z),v))
   for h,ds,v in sorted(options,reverse=True):
    if score+h>best:f(v,active+[ds],h-len(ds))
 try:
  for u in pts:
   w=nz[u];opts=[(color(w)+1,(u,),w)]
   for z in bits(bi[u]):
    v=w&nz[z];opts.append((color(v)+2,(u,z),v))
   for h,ss,v in sorted(opts,reverse=True):
    if h>best:f(v,[ss],h-len(ss))
 except TimeoutError:pass
 # independent ensure quotas are pairwise incompatible and each pair is strictly refined
 for A,B in combinations(bestv,2):
  assert all(S[i][q]==O or S[h][j]==O for i,j in A for h,q in B)
 for A in bestv:
  if len(A)==2:
   (i,j),(h,q)=A;assert sign(sub(mul(S[i][j],S[h][q]),mul(S[i][q],S[h][j])))>0
 state={'verified':True,'score':best,'groups':bestv,'nodes':nodes};print(state);return state
if __name__=='__main__':
 a=ArgumentParser();a.add_argument('--secs',type=float,default=75);a.add_argument('--fold',action='store_true');a.add_argument('out');t=a.parse_args();v=run(load(t.fold),t.secs,not t.fold);Path(t.out).write_text(json.dumps(v)+'\n')
