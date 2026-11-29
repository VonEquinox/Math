"""Given literal rows of a physical four-body reconstruct all legal multihit columns and all tangent-eligible natives, not just those actually used in the body, for candidate generalized capacities."""
from original16_exact_finish import *
from pathlib import Path
from itertools import combinations
import json
def work(f,sense):
 V=[[tuple(map(Q,z))for z in v]for v in json.loads(f.read_text())['vertices']];A=[tuple(div(z,w[3])for z in w[:3])+ (div(ONE,w[3]),)for w in V if sign(w[3])==sense]
 if sense<0:A=[tuple(map(neg,a))for a in A]
 n=len(A);Y=set();one=set();P0={x:i for i,x in enumerate(P)}
 F=lambda v,f:sumq(map(mul,v,f));T=[[F(a,f)for a in A]for f in E]
 for v,p in enumerate(P):
  idx=[i for i,f in enumerate(E)if F(f,p)==O]
  if any(all(sign(sub(t[a],t[i]))>=0 for a in range(n)for t in[T[q]for q in idx])for i in range(n)):one.add(v)
 for i,j in combinations(range(n),2):
  d=minus(A[i],A[j])
  for x in range(30):
   for y in range(30):
    if x==y:continue
    z,err=ray(d,x,y)
    if err:continue
    c=minus(z,A[i]);K=[plus(a,c)for a in A]
    if any(not val(w)for w in K):continue
    k={P0[scale(div(ONE,w[3]),w)]for w in K if scale(div(ONE,w[3]),w)in P0};assert len(k)>=2 and k<=one
    Y.add(sum(1<<a for a in k))
 ds=[(0,0)]
 for e in Y:
  if len(ds)>2000000:break
  ds+= [(a|e,k+1)for a,k in ds]
 out=[max(min(len(one),a.bit_count()+q-k)for a,k in ds if k<=q)for q in range(1,31)];print(f.parent.name,f.name,'shore',sense,'rows',n,'eligible',len(one),'multi',len(Y),'processed subset count',len(ds),'witnessed (all if processed=2**multi) capacities',out,flush=True);return out
if __name__=='__main__':
 import sys
 for fn in sys.argv[1:]:work(Path(fn),1)
