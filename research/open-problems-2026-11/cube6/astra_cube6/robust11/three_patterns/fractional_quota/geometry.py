"""Weights count true vertices in the seven nonexceptional orbits of the marked seven-label geometry; eighth coordinate is the singled-out vertex."""
from itertools import combinations
from collections import Counter
from pathlib import Path
def geometry(f):
 U={}
 for s in range(1,128):
  a=(s&3).bit_count();b=(s>>2).bit_count()
  if a+b>3 or s==3:continue
  U.setdefault((a,b),[]).append(s)
 K=sorted(U);V=[U[j]for j in K]+[[3]];shape=set();columns={}
 for l in Path(f).read_text().splitlines():
  z=list(map(int,l.split()));d=z[0];shape.add((d,tuple(sorted(z[1:7]+[2*d-sum(z[1:7])]))))
 assert len(shape)==243
 for d,c in sorted(shape):
  for aa in sorted(set(combinations(c,2))):
   B=list(c)
   for z in aa:B.remove(z)
   r=aa+tuple(B);col=tuple(sum(sum(r[i]for i in range(7)if s>>i&1)==d for s in L)for L in V)
   columns.setdefault(col,(d,r))
 return K,[len(e)for e in V],columns
