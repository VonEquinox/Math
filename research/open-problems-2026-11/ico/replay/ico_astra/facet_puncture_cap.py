"""True original P after relaxing one regular facet; all computations over Q(phi)."""
from refined_cnf import load
from reflection_search import vs,fs,F
from construct_ico import *
from residual_screen import div
from itertools import combinations
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
@lru_cache(None)
def cap(omit):
 normals=[tuple(div(x,F[f][1])for x in F[f][0])for f in fs];pts={}
 for i,j,k in combinations([e for e in range(32)if e!=omit],3):
  A,B,C=(normals[t]for t in(i,j,k));u,v,w=cross(B,C),cross(C,A),cross(A,B);d=dot(A,u)
  if d==O:continue
  x=tuple(div(add(add(a,b),c),d)for a,b,c in zip(u,v,w));g=[sub(U,dot(x,t))for t in normals]
  if all(sign(w)>=0 for i,w in enumerate(g)if i!=omit):pts[x]=tuple(i for i,w in enumerate(g)if i!=omit and w==O)
 assert set(vs)<=set(pts)
 E=sorted(set(pts)-set(vs));print('type',len(fs[omit]),'facet',omit,'#verts',len(pts),'extra',[(x,pts[x])for x in E],'depth',[(div(dot(normals[omit],x),U))for x in E],flush=True)
 for e in E: assert sign(sub(U,dot(normals[omit],e)))<0
 return normals,pts,E
if __name__=='__main__':
 for m in(3,5):cap(next(i for i,v in enumerate(fs)if len(v)==m))
