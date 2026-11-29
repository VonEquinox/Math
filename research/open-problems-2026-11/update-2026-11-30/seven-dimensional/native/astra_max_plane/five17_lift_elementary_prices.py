"""Short label-dependent prices for one-split impossibility. Search a few elementary weight types on the 16 complement classes using relabelings of at most two labels. Finite testing obtains an explicit catalogue; claimed coverage always verified directly."""
from five17_raw_template_library import get0,P
from five17_single_lift import systems
from collections import Counter
from itertools import combinations,product,permutations
import numpy as np
L,T=systems();T=np.array([t for t,o in T],dtype=int);S0=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);U0=np.array([s if s.bit_count()<=2 else s^31 for s in range(32)],dtype=int);SZ=np.array([s.bit_count()for s in U0]);org=[]
for d,*a in L:
 u=S0@a[:5];org.append(np.array([u==s for s in sorted(set(u))],dtype=int))
def get(q):
 # optional distinguished label0, or distinguished 2-subset {0,1}; weight a short-side by its size and its intersection count with distinguished set.
 k=(1<<q)-1;col=[(s.bit_count(),(s&k).bit_count())for s in U0];bins=sorted(set(col));B=np.eye(len(bins),dtype=int)[[bins.index(x)for x in col]];rst=[];dx=[]
 for a in org:
  m=sorted(set(map(tuple,a@B)));key=tuple(m)
  if key not in rst:rst.append(key)
  dx.append(rst.index(key))
 idx={h:i for i,h in enumerate(L)};allD=[];dist=list(combinations(range(5),q))
 for ss in dist:
  p=list(ss)+[i for i in range(5)if i not in ss]+[5];tab=np.array([dx[idx[(d,*[aa[j]for j in p])]]for d,*aa in L]);allD.append(np.eye(len(rst),dtype=np.int16)[tab[T]].sum(axis=1,dtype=np.int16))
 aa=np.stack(allD,axis=1);v,ix=np.unique(aa.reshape(-1,len(rst)),axis=0,return_inverse=True);return B,[np.array(a)for a in rst],v,ix.reshape(len(T),len(dist)),dist,bins
def search(q):
 B,rst,v,ix,dist,bins=get(q);print(q,'bins',bins,'row orbits',len(rst),'cover types',len(v),flush=True);c=Counter();D={};au=None
 def batch(w):
  nonlocal au
  a=np.stack([(u@w.T).max(axis=0)for u in rst]);gap=6*(B.sum(axis=0)@w.T)-v@a;pos=gap[ix].max(axis=1)>0;h=pos.sum(axis=0)
  if au is None:au=pos.any(axis=1)
  else:au|=pos.any(axis=1)
  for j in np.flatnonzero(h>=1):
   p=bytes(np.packbits(pos[:,j]));x=tuple(w[j]);old=D.get(p)
   if old is None or (sum(x),max(x),x)<(sum(old),max(old),old):D[p]=x
 # Search small weights; all positive messages must be inferrable by direct score not numerical optimizer. Restrict empty >=3 since both LP and all prior certificates give this weight largest.
 N=5 if q==1 else 6;ww=[]
 for x in product(range(1,25),*(range(0,7)for i in range(2)),*(range(0,4)for i in range(N-3))):
  if not min(max(x[1:]),max(x[3:]))or np.gcd.reduce(x)>1:continue
  ww.append(x)
  if len(ww)==180:batch(np.array(ww));ww=[]
 if ww:batch(np.array(ww))
 shapes=list(D);hs=np.array([np.unpackbits(np.frombuffer(y,dtype=np.uint8))[:len(T)]for y in shapes],dtype=bool);left=au.copy();sel=[]
 while left.any():
  j=np.argmax(hs[:,left].sum(axis=1));sel.append((list(map(int,D[shapes[j]])),int(hs[j,left].sum())));left[hs[j]]=False
 print('marked cardinal',q,'covers',int(au.sum()),'best',int(hs.sum(axis=1).max()),'number masks',len(D),'greedy short dictionary',sel,flush=True);return sel
if __name__=='__main__':
 import sys
 for z in sys.argv[1:]:search(int(z))
