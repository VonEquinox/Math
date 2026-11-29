"""Primitive four-base generators and raw seven-dimensional lifts, with no affine re-fit across contractions. Can extract all 180 honest templates before testing the original 127 points."""
from pathlib import Path
import itertools,math,sys,collections,numpy as np
from four15_real_templates import run,E,V,C
from functools import cache
from collections import Counter,defaultdict
dt=np.dtype([('mask','<u8',2),('sig','<i4'),('base','<i4'),('trig','<i4'),('off','<i4'),('v','<i2',9),('pad','<i2',3)])
def atlas(path):return np.memmap(path,dtype=dt,mode='r')
@cache
def templates():
 U=run()
 def permute(h,p):
  t=0
  for s in V:
   if h>>s&1:
    y=sum(1<<p[i]for i in range(5)if s>>i&1);t|=1<<min(y,31^y)
  return t
 allfull=set()
 for p in itertools.permutations(range(5)):
  z=sorted(abs(x)for x in [permute(h,p)for h in C]+[permute(C[0],p)])
  for L in U:allfull.add(tuple(z+sorted(permute(h,p)for h in L)))
 assert len(allfull)==180;fixed=Counter(C[E.index(e)]for e in[(0,1),(1,2)]);part=[]
 for full in sorted(allfull):
  q=Counter(full);q.subtract(fixed);q[0]=1;assert all(v>=0 for v in q.values())and sum(q.values())==14;part.append(tuple(sorted(x for x,h in q.items()for j in range(h))))
 return tuple(part)
def simple(aa):
 B=defaultdict(list)
 for j in np.where(aa['trig']>=0)[0]:
  x=aa[j];B[x['base']].append((int(x['trig']),tuple(map(int,x['v']))))
 O=set()
 for L in templates():
  u=tuple(h for h in L if h in C);assert len(u)==9;O.add(u)
 print('template edge demands',len(O),'cut options',[(e,len(B[h]))for e,h in zip(E,C)]);print('native edge total assignments',[(str({E[C.index(h)]:m for h,m in Counter(u).items()if m>1}),math.prod(math.comb(len(B[h])+m-1,m) for h,m in Counter(u).items()))for u in O])
if __name__=='__main__':simple(atlas(sys.argv[1]))
