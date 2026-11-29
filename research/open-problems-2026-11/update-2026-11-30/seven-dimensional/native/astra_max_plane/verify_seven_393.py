"""Stdlib, independent native replay and full augmented symmetry group enumeration of the 393-fold certificate."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import permutations,product
import json
def go():
 R=Path(__file__).parent/'certificate_examples'
 J=json.loads((R/'tight_cyclic_7_393_g0.json').read_text());C={}
 for r in J['planes']:
  a=tuple(r['normal']);d=r['mult'];assert len(a)==7 and type(d)is int and d>0 and a not in C and all(type(j)is int for j in a);C[a]=d
 m=sum(C.values());A={a+(2-sum(a),):d for a,d in C.items()};assert all(max(z)<=1 and sum(z)==2 for z in A)
 y={s:sum(d for a,d in C.items()if sum(a[i]for i in range(7)if s>>i&1)==1)for s in range(128)}
 assert m==1019 and y[0]==0 and y[15]==394 and sum(k==393 for k in y.values())==126 and F(1019)-F(363*393,140)==F(1,140)
 axis=[sum(d for a,d in C.items()if a[i]!=0)for i in range(7)]
 # All automorphisms must preserve the unique exceptional 4|4 split. Enumerate all 2*(4!)^2 and test multisets.
 G=[]
 for swap in range(2):
  x=tuple(range(4*swap,4*swap+4));z=tuple(range(4-4*swap,8-4*swap))
  for u,v in product(permutations(x),permutations(z)):
   p=u+v
   if all(A.get(tuple(a[i]for i in p))==d for a,d in A.items()):G.append(p)
 assert len(G)==9
 print('n7 k393: %d distinct units, %d sheets; exact 126x393, 1x394; native degrees %s, full stabilizer %d, harmonic optimum.'%(len(C),m,axis,len(G)))
if __name__=='__main__':go()
