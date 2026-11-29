"""Three common same-ray slots have a common projective center for each of their three edge pencils; these three centers are different, collinear and exterior to the true convex target. The order near/far for a finite center, or sign for a center at infinity, is uniform over ALL contexts with a fixed ordered pair of source labels."""
from eight_physical_mirror_pencils import h,build,sub,add,neg,dot,O,U,div,mul,sign
from construct_ico import diff,cross
from itertools import combinations
from pathlib import Path
from collections import defaultdict,Counter
import json
def run():
 V,F=build();ch=list(combinations(range(30),2));idx={p:i for i,p in enumerate(ch)};D=defaultdict(set)
 for v in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  a,b,c=map(int,v.split())
  if c<0:D[c].update([a,b])
 E={i:sorted(v)for i,v in D.items()if len(v)>=3};assert Counter(map(len,E.values()))=={3:140,4:30,5:72,13:15}
 maps={};edges=defaultdict(list);cent={}
 for c,v in E.items():
  i,j=ch[v[0]];a,b=ch[v[1]];p=V[i];d=diff(V[j],V[i]);t=diff(V[b],V[a]);w=diff(V[a],V[i]);N=cross(d,t)
  if all(t0==O for t0 in N):X=(*d,O)
  else:
   k=next(i for i in range(3)if N[i]!=O);z=div(cross(w,t)[k],N[k]);X=(*tuple(add(q,mul(z,s))for q,s in zip(p,d)),U)
  cent[c]=X;mp={}
  for x in v:
   i,j=ch[x]
   if X[-1]==O:s=sign(dot(diff(V[j],V[i]),X[:3]))
   else:
    t1=diff(V[i],X[:3]);t2=diff(V[j],X[:3]);s=sign(sub(dot(t2,t2),dot(t1,t1)))
   assert s in(-1,1)and i not in mp and j not in mp;mp[i]=(j,s);mp[j]=(i,-s);edges[i,j].append((c,s));edges[j,i].append((c,-s))
  maps[c]=mp
 C=Counter();wit={}
 for a,left in maps.items():
  for b,right in maps.items():
   if b==a:continue
   for p,(q,sa)in left.items():
    if p not in right:continue
    v,sb=right[p]
    if v==q:continue
    for c,sc in edges[q,v]:
     if c in(a,b):continue
     k=(a,b,c,sa,sb,sc);C[k]+=1
     if k not in wit:wit[k]=[]
     wit[k].append((p,q,v))
 print('unfiltered proper directed triple-pencil motif capacity histogram',sorted(Counter(C.values()).items()),flush=True)
 def coll(a,b,c):
  U,V,W=(cent[z]for z in(a,b,c))
  for i,j,k in combinations(range(4),3):
   if dot((U[i],U[j],U[k]),cross((V[i],V[j],V[k]),(W[i],W[j],W[k])))!=O:return False
  return True
 hist=Counter();sets={}
 for k,v in C.items():
  if v<3:continue
  ix=tuple(sorted(k[:3]))
  if ix not in sets:sets[ix]=coll(*ix)
  if sets[ix]:
   assert len({x for q in wit[k]for x in q})==3*v
   hist[v]+=1
 print('directed common-3-context pencil triples with exact physical source-center collinearity',sorted(hist.items()),'max',max(hist,default=2),flush=True)
 if hist:
  for k,v in C.items():
   if v==max(hist)and sets.get(tuple(sorted(k[:3]))):print('sharp candidate',k,wit[k],[cent[i][-1]==O for i in k[:3]],flush=True);break
 return C,sets,wit,cent
if __name__=='__main__':run()
