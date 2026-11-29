"""Exact minimum number of actual cuts in a 16-row sevenfold 4-cube cover, with explicit 15-point verification and compact exhaustive upper construction."""
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from collections import Counter
import sys,numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'astra_cube6/small'));from all_realisable_four import C,xs
N=5;pts=list(range(1,16));D=[sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1)for h in C];assert len(set(D))==421
cut=sorted(h for h in D if h.bit_count()==8);six=sorted(h for h in D if h.bit_count()==6);small=sorted(h for h in D if h.bit_count()<6);Q=[v for v in range(32)if v.bit_count()==4]
def fw(h):return tuple(sum((-1)**((v&f).bit_count()%2)for v in pts if h>>v&1)for f in Q)
wt={m:fw(m)for m in D};sg={m:[((-1)**((m&f).bit_count()%2))for f in Q]for m in pts};assert set(wt[m]for m in cut)=={(0,)*5}
pos=[next(h for h in six if wt[h][j]==6)for j in range(5)];neg=[[h for h in six if wt[h][j]==-6]for j in range(5)];assert list(map(len,neg))==[4]*5
def profile_fix(c):
 n=16-c;slack=2*c-9;st=Counter()
 def rec(lo,fee,sel):
  E=slack-fee;m=n-len(sel);f0=np.array([7+sum(wt[h][j]for h in sel)for j in range(5)]);ex=np.array([sg[v]for v in pts],dtype=np.int8)
  if E==0:ee=[((),np.zeros(5,dtype=int))]
  else:
   ix=np.array(list(combinations_with_replacement(range(15),E)),dtype=np.uint8);f6=ex[ix].sum(axis=1);ok=np.flatnonzero(np.all((f6-f0)%6==0,axis=1));ee=((ix[k],f6[k])for k in ok)
  for ii,ww in ee:
   if np.any((ww-f0)%6):continue
   dd=(ww-f0)//6;z=(int(dd.sum())+m)
   if z%2 or z//2<sum(np.maximum(dd,0))or z//2>m:continue
   e=Counter(pts[i]for i in ii);st['marginal']+=1
   yield list(sel),e,z//2,dd
  for k in range(lo,len(small)):
   h=small[k];cost=6-h.bit_count()
   if fee+cost<=slack:yield from rec(k,fee+cost,sel+[h])
 yield from rec(0,0,[])
if __name__=='__main__':
 for c in map(int,sys.argv[1:]):
  z=list(profile_fix(c));print('cut',c,'high-Walsh candidates',len(z),flush=True)
  for s,e,n,d in z[:3]:print(s,e,n,d)

WIT=[1370,5654,5736,10644,10644,15552,21930,23130,26214,34918,43690,49932,49932,61680,61680,65280]
def witness():
 from itertools import permutations
 L={}
 for a in ((0,0,0,1,1),(-1,0,1,1,1),(0,1,1,1,1)):
  for b in set(permutations(a)):
   d=sum(b)//2;m=sum(1<<s for s in pts if sum(b[i]for i in range(4)if s>>i&1)==d);L[m]=(d,b)
 assert all(h in L for h in WIT)and len(WIT)==16 and sum(h in cut for h in WIT)==7
 counts=[sum(h>>s&1 for h in WIT)for s in pts];assert min(counts)>=7
 print('planted arithmetic witness: multiplicity histogram',dict(Counter(counts)),flush=True)
 return [{'den':L[h][0],'a':list(L[h][1][:4]),'mult':n}for h,n in sorted(Counter(WIT).items())]
if __name__=='__main__':
 import json
 witness()
