"""A single total-support-minimal nonnegative factorization is simultaneously locally independent on both shores. Three maximal rank pairs suffice. CNF never maximalizes either support."""
from near_symmetric_support import E,D,anchors,here,strict
from reflection_search import G
from itertools import combinations
from pathlib import Path
import sys
def build(s,t,out):
 assert s+t==15 and s in (7,8,9);n,m,w=32,30,11;N=(n+m)*w;F=[]
 def new():
  nonlocal N
  N+=1;return N
 def add(*a):F.append(a)
 L=range(w);a=[[1+i*w+k for k in L]for i in range(n)];b=[[1+(n+j)*w+k for k in L]for j in range(m)]
 def threshold(xs,h):
  old=[]
  for i,x in enumerate(xs):
   cur=[new()for j in range(min(h,i+1))]
   for k,y in enumerate(cur):
    p=old[k]if k<len(old)else None;q=old[k-1]if k>0 else None
    if p:add(-p,y)
    add(-x,*([-q]if q else []),y);add(-y,*([p]if p else []),x)
    if q:add(-y,*([p]if p else []),q)
   old=cur
  return old
 for i,j in D:
  for l in L:add(-a[i][l],-b[j][l])
 z=[]
 for i,j in E:
  a0=[]
  for l in L:
   v=new();a0.append(v);add(-v,a[i][l]);add(-v,b[j][l]);add(-a[i][l],-b[j][l],v)
  z.append(a0);add(*a0)
 # Each derived requirement only LOWER bounds the count of vertices with a one-smaller support.
 pent=[i for i in range(n)if sum(f==i for f,h in D)==5];assert len(pent)==12
 for X,cap,eligible,h in [(a,t-3,pent,3),(b,s-3,list(range(m)),9)]:
  good=[]
  for j,row in enumerate(X):
   c=threshold(row,cap+1);add(-c[-1])
   if j in eligible:good.append(-c[cap-1])
  add(threshold(good,h)[-1])
 an=anchors(list(range(len(E))),w)
 for l,e in enumerate(an):add(z[e][l])
 for l in range(len(an),w-1):
  prev=[]
  for i in range(n):
   x,y=a[i][l:l+2];add(*prev,-x,y)
   if i<n-1:
    k=new();add(*prev,-x,-y,k);add(*prev,x,y,k);prev=[-k]
 # Valid determinant pair seeds. multi[e] is true exactly when two or more actual labels own e.
 idx={p:i for i,p in enumerate(E)};mult=[threshold(zz,2)[1]for zz in z]
 seed=[((0,1),(24,2)),((0,4),(1,6)),((0,4),(24,12)),((0,3),(8,10)),((0,4),(25,6)),((1,4),(27,6))]
 pa={tuple(sorted((idx[g[i],g[32+j]],idx[g[h],g[32+k]])))for (i,j),(h,k)in seed for g in G};assert pa<=set(strict)
 for e,d in pa:
  for l in L:add(mult[e],mult[d],-z[e][l],-z[d][l])
 # Known symmetry-free oriented hemi-minor necessities: each pair of generators reaches >=4 vertices on either shore.
 for X in [a,b]:
  for u,v in combinations(L,2):
   h=[]
   for row in X:
    q=new();add(-row[u],q);add(-row[v],q);add(-q,row[u],row[v]);h.append(q)
   add(threshold(h,4)[-1])
 with open(out,'w')as f:
  print('p cnf',N,len(F),file=f)
  for r in F:print(*r,0,file=f)
 print('joint actual supports, rank pair',s,t,'caps rows/cols',t-3,s-3,'9 tighter cols +3 tighter pentavalent rows; variables clauses',N,len(F),'anchors',len(an),flush=True)
if __name__=='__main__':s=int(sys.argv[1]);build(s,15-s,sys.argv[2])
