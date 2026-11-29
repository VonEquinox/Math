"""Independent reverse traversal: start with EVERY true three-by-four rank-one comparison (three full physical four-vertex columns), then add the missing fifth row of the first two columns. Reconstruct directions from exact raw native chord coordinates, NOT the prior 257 signed tangent masks or the forward atlas."""
from eight_physical_mirror_pencils import h,build,dot,sub,add,div,mul,O,sign
from construct_ico import diff,cross
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
def run():
 X,_=build();s=dot(X[0],X[0]);ch=list(combinations(range(30),2));pencils=defaultdict(set)
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,p=map(int,l.split())
  if p<0:pencils[p].update([i,j])
 D=[]
 for pp,ss in pencils.items():
  if len(ss)<4:continue
  E=[ch[i]for i in sorted(ss)];(a,b),(c,d)=E[:2];u=diff(X[b],X[a]);v=diff(X[d],X[c]);w=diff(X[c],X[a]);n=cross(u,v)
  if n==(O,O,O):sg=[sign(dot(t,u))for t in X]
  else:
   ix=next(i for i,t in enumerate(n)if t!=O);z=div(cross(w,v)[ix],n[ix]);pole=[add(x,mul(z,y))for x,y in zip(X[a],u)];sg=[sign(sub(dot(t,pole),s))for t in X]
  A={i if sg[i]>0 else j:j if sg[i]>0 else i for i,j in E};assert len(A)==len(E)and all(sg[i]>0 and sg[j]<0 for i,j in A.items());D.extend([A,{v:k for k,v in A.items()}])
 G=defaultdict(dict)
 for k,q in enumerate(D):
  for A in combinations(sorted(q),4):
   B=tuple(q[j]for j in A);assert B not in G[A];G[A][B]=k
 def ok(B,C):
  p=sorted(range(4),key=B.__getitem__);return tuple(C[i]for i in p) in G.get(tuple(B[i]for i in p),())
 seen=defaultdict(set);cnt=0
 for A,ns in G.items():
  for B,k in ns.items():
   for C in ns:
    if set(B)&set(C)or not ok(B,C):continue
    cnt+=1
    for x,y in D[k].items():
     if {x,y}&(set(A)|set(B)|set(C)):continue
     xs=A+(x,);ys=B+(y,);I=sorted(range(5),key=xs.__getitem__);key=tuple(xs[i]for i in I),tuple(ys[i]for i in I);seen[key].add(I.index(4))
 assert max(map(len,seen.values()))==1 and len(seen)==1020
 print('PASS reverse native audit using raw physical chords; ordered 4-row 3-column complete contexts',cnt,'five-row oriented double arrays admitting any four-row extra',len(seen),'max distinct missing rows',max(map(len,seen.values())),'so both K3,5 and K5,6 minus four matching entries impossible.',flush=True)
if __name__=='__main__':run()
