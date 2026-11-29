import os,sys
from pathlib import Path
from functools import lru_cache
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
sys.path[:0]=[str(H),str(H.parent/'ico_mining')]
from original_balanced_real import data0
from polar_threelevel_pencils import O,Q,sub,neg,mul,div,sumq,sign
from gale_full_vertex_space import ref,ker
def norm(v):
 assert all(sign(x)>=0 for x in v)
 q=next(x for x in v if x!=O);return tuple(div(x,q)for x in v)
@lru_cache(None)
def models(want):
 S,G=data0();out=[]
 for L in (H/'original_balanced_le22.dat').read_text().splitlines():
  w,*v=L.split()
  if int(w) not in want:continue
  v=list(map(Q,v));beta=tuple(zip(v[::2],v[1::2]));end=[{},{}];V=[];E=[]
  for j in range(30):
   s=[v[j]for v in S];g=[sumq(mul(a,b)for a,b in zip(beta,z))for z in zip(*G[j])]
   u=[div(x,y)for x,y in zip(g,s)if y!=O];l,r=u[0],u[0]
   for x in u:
    if sign(sub(x,l))<0:l=x
    if sign(sub(x,r))>0:r=x
   p=[norm([sub(x,mul(l,y))for x,y in zip(g,s)]),norm([sub(mul(r,y),x)for x,y in zip(g,s)])];e=[]
   for k,v in enumerate(p):
    if v not in end[k]:end[k][v]=len(V);V.append(v)
    e.append(end[k][v])
   E.append(tuple(e))
  z=tuple(sum(1<<i for i,x in enumerate(v)if x==O)for v in V)
  out.append((int(w),beta,tuple(V),tuple(E),z))
 return out
