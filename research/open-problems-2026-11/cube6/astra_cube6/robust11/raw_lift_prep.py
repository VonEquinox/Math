"""Translate viable original 5-dimensional restrictions and a chosen contracted label into a true (x5=0,x5=1) six-dimensional trace pair."""
from five_decor_24 import *
D,z,rr=prepare();out=P/'raw-lift-table.in';from functools import lru_cache
with out.open('w')as o:
 print(len(D),file=o)
 for h,lst in sorted(D.items()):print(h,len(lst),*sorted(lst),file=o)
perms=[]
for g0 in range(6):
 pm=[i for i in range(6)if i!=g0]+[g0]
 g=[pm.index(i)for i in range(6)]
 def x(s):return sum(1<<g[i]for i in range(6)if s>>i&1)
 perms.append([x(s)^63 if x(s)&32 else x(s)for s in range(32)])
@lru_cache(None)
def unit(b):return mask([1-i for i in b],1,5)
@lru_cache(None)
def turn(h,g):return trmask(h,perms[g])
for file in sys.argv[1:]:
 kind=Path(file)
 with (P/(kind.stem+'-raw-lift.in')).open('w')as o:
  for i,l in enumerate(kind.read_text().splitlines()):
   q=json.loads(l)
   if len(q)==2:
    h,B=q;ms=tuple(sorted([h]+[unit(tuple(b))for b in B]))
   else:ms=tuple(sorted(unit(tuple(b))for b in q))
   assert len(ms)==25
   for g in range(6):print(i,g,*(turn(h,g) for h in ms),file=o)
 print('prepared',kind,flush=True)
