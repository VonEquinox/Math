"""A genuine five-dimensional severe sheet is a noncut not contained in any 12-point genuine noncut. In 17 sheets @ multiplicity 7: 2 c - q_severe >= 9 (including nonmaximal original sheets)."""
from functools import cache
from itertools import permutations,combinations
import numpy as np,sys
from pathlib import Path
@cache
def dense():
 X=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);B=[]
 for d,z in [(1,(-1,0,0,1,1,1)),(2,(0,0,1,1,1,1))]:
  for a in set(permutations(z)):B.append(sum(1<<s for s,x in enumerate(X@a==d)if x))
 return X,tuple(B)
@cache
def val(d,z): # 2 if cut, 0 if can be enlarged to dense, -1 otherwise
 if z==tuple([0]*4+[d,d]):return 2
 X,B=dense();hit=sum(1<<s for s,v in enumerate(X@z==d)if v)
 return 0 if any(h&hit==hit for h in B)else -1
if __name__=='__main__':
 from five7_cut_frontier import gen
 A,C,H=gen();size=A.sum(axis=1);X,B=dense();assert len(B)==75 and not np.any(size==9);assert all(v>=0 or  sum(A[i])<=10 for i,(d,*a)in enumerate(H)for v in [val(d,tuple(sorted(a)))]);q=np.array([(-1)**s.bit_count()for s in range(1,32)]);assert set((A[size==10]@q).tolist())=={-10,10}and set((A[(size==12)|(size==16)]@q).tolist())=={0};print('all',len(H),'candidate 5D sheets; intrinsic dense containment and top parity verified')
if __name__=='__main__':
 import json
 f=Path(__file__).resolve().parent.parent/'astra_cube6/small/five_7_17/g102.json';J=json.loads(f.read_text());sol=J['solutions'][0];cut=[sum(1<<(s-1)for s in range(1,32)if(s>>i^s>>j)&1)for i,j in J['cuts']];M={sum(1<<int(i)for i in np.flatnonzero(row)) for row in A[~C.astype(bool)]};assert all(s in M for s in sol)and len(cut)==6 and sum(not any(s&b==s for b in dense()[1])for s in sol)==1;assert min(sum(h>>i&1 for h in cut+sol)for i in range(31))>=7;print('native sharp witness',len(cut),len(sol),min(sum(h>>i&1 for h in cut+sol)for i in range(31)))
