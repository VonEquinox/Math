"""Combine independently justified count subsets by exact intersection."""
import sys
from pathlib import Path
def read(path):
 d={}
 with open(path) as f:
  for l in f:
   g,o,n=map(int,l.split());k=(g,o);assert k not in d
   if n<0:d[k]=None;continue
   r={}
   for _ in range(n):
    mask,h,*ids=map(int,next(f).split());assert len(ids)==h;v=tuple(sorted(ids));r[v]=r.get(v,~0)&mask
   d[k]=r
 return d
targ,of,*rs=sys.argv[1:];D=list(map(read,rs))
with open(of,'w') as f:
 for z in open(targ):
  g,o=map(int,z.split()[:2]);m={}
  for r in D:
   q=r.get((g,o),{})
   if q is None:m=None;break
   for k,b in q.items():m[k]=m.get(k,~0)&b
  if m is None or not all(m.values()):print(g,o,-1,file=f);continue
  print(g,o,len(m),file=f)
  for k,b in m.items():print(b,len(k),*k,file=f)
