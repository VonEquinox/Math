from collections import Counter
from itertools import product
from pathlib import Path
import sys
D=Path(sys.argv[2])
A={tuple(sorted(map(abs,map(int,l.split('\t')[1].split()))))for l in list(Path(sys.argv[1]).open())[1:]};assert len(A)==143;F=[]
for w in sorted(A):
 h=sum(sum(v*e for v,e in zip(w,s))==0 for s in product((-1,1),repeat=8))//2
 if h<=16:continue
 for den in sorted(set(w)-{0}):
  a=list(w);a.remove(den);at=Counter(a);vals=sorted(t for t in at if t)
  for j in product(*(range(at[v]+1)for v in vals)):
   signed=sorted([0]*at[0]+[z for p,m in zip(vals,j)for z in [-p]*m+[p]*(at[p]-m)])
   F.append((den,*signed,h))
assert len(F)==806
(D/'n9_rank7_function_orbits.txt').write_text(''.join(' '.join(map(str,v))+'\n'for v in F))
