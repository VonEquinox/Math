"""Geometric orientations of a near-tight integer orbit histogram: over F2, a surplus-one refined orbit has exactly one odd location. A full equality has no odd location."""
from near_symmetric_support import *
from reflection_search import G
import numpy as np
def run():
 H=json.loads((here/'orbit_hist_feasible.json').read_text());rr=np.load(here/'rectangle_orbit_counts.npz')['reps'];R=[];cat=[]
 for z,(h,t)in enumerate(H):
  a,b,sz=map(int,rr[h]);types=sorted({(action(i,a),action(j,b))for i,j in Gtab});assert len(types)==sz;cat.append(types)
  for i,u in enumerate(types):R.append((z,i,u))
 modes=[((0,3),(1,6)),((0,4),(24,20)),((0,3),(2,2)),((1,4),(24,12))];cs=[];blocks=[];sur=[]
 for (i,j),(a,b)in modes:
  o=sorted({tuple(sorted(((g[i],g[32+j]),(g[a],g[32+b]))))for g in G});off=len(cs);blocks.append(range(off,off+len(o)));cs+=o
  v=0
  for z,(h,t)in enumerate(H):
   aa,bb=cat[z][0];v+=t*sum(any(aa>>x&bb>>y&1 for x,y in q)for q in o)
  sur.append(v-2*len(o))
 assert sur==[0,1,1,1]
 K=len(cs);base=0;cols=[];nfix=next(j for j,(h,t)in enumerate(H)if t==1)
 for z,k,(aa,bb)in R:
  x=1<<(K+z)
  for i,q in enumerate(cs):
   if any(aa>>a&bb>>b&1 for a,b in q):x|=1<<i
  if z==nfix:
   if k==0:base^=x
  else:cols.append(x)
 for z,(h,t)in enumerate(H):
  if t%2:base^=1<<(K+z)
 piv={}
 for w in cols:
  while w:
   i=w.bit_length()-1
   if i not in piv:piv[i]=w;break
   w^=piv[i]
 def res(w):
  for i in sorted(piv,reverse=True):
   if w>>i&1:w^=piv[i]
  return w
 q0=res(base);sources=[Counter(res(1<<i)for i in o)for o in blocks[1:]]
 A,B,C=sources;count=sum(v*h*C.get(q0^a^b,0)for a,v in A.items()for b,h in B.items())
 print('fixed singleton histogram family type',H[nfix],'mod2-syndrome constraints',K+len(H),'rank',len(piv),'surpluses',sur,'error-coset class counts',list(map(len,sources)),'compatible / total triples of exceptional positions',count,np.prod([len(z) for z in blocks[1:]]),flush=True)
if __name__=='__main__':
 from collections import Counter
 run()
