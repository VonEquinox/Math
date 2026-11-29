"""Next search (not an assumed result): integral grouping of 4-cut perfect-matching sheet types by its whole graph automorphism group. No symmetry imposed on actual sheet multiplicities."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
from collections import defaultdict
import sys,numpy as np
from seven19_layers import signatures
from seven_pack_sat import charges
E=((0,1),(2,3),(4,5),(6,7));G=297024
def pk(s):
 q=[(s>>i&1)+(s>>j&1)for i,j in E];a=tuple(sorted(q));b=tuple(sorted(2-v for v in q));return min(a,b)
P=sorted({pk(s)for s in range(1,128)});C=np.array([[int(pk(s)==k) for s in range(1,128)]for k in P]);X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);R=np.array([7-sum(((s>>i)^(s>>j))&1 for i,j in E)for s in range(1,128)]);W=[(1,3),(2,4),(3,4),(4,4)]
def main(tab,profiles,out):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];pr=[(list(map(int,a.split())),[tuple(map(int,el.split(':')))for el in b.split()])for a,b in(l.split('|')for l in Path(profiles).read_text().splitlines())]
 @cache
 def opt(i):
  A=set()
  for (d,*v) in H[I[i]]:
   v=tuple(v)
   for pairs in {tuple(sorted(tuple(sorted(p[2*j:2*j+2]))for j in range(4)))for p in set(permutations(v))}:
    b=sum(pairs,()); hit=X@b==d;val=tuple(map(int,C@hit));marks=[];bad=False
    for z,k in W:
     true=0
     for e in combinations(range(4),z):
      vals=sorted([sum(pairs[j])for j in e]+[u for j in range(4)if j not in e for u in pairs[j]])
      sums={0}
      for u in vals:sums|={x+u for x in list(sums)}
      # Only first two contractions attain the lower-dimensional optimal size, so an empty restriction is fatal there, but not necessarily after >=3.
      if d not in sums and z<=2:bad=True
      true+=int(vals==[0]*(6-z)+[d,d])
     marks.append(true)
    ch=charges((d,*b),E)
    if bad or 2 in ch:continue
    A.add(val+tuple(marks)+(-sum(a>0 for a in ch),))
  return sorted(A)
 import json
 L={i:opt(i)for i in sorted({i for _,l in pr for i,n in l})};d=(C@R).tolist()+[12,24,24,5,-8];Path(out).write_text(json.dumps(dict(groups=P,layers=[min(sum(k),8-sum(k))for k in P],target=d,options=L,profiles=pr),separators=(',',':')));print('profiles',len(pr),'types',len(L),'options',sum(len(v)for v in L.values()),'coordinates',len(d),flush=True)
if __name__=='__main__':main(*sys.argv[1:])
