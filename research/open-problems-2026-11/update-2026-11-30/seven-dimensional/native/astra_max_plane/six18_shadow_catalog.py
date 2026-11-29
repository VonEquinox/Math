"""All category-preserving upper masks for native 6D sheets on a marked fold to 5D. For every genuine noncut shadow, an upper mask whose shadow is still noncut. Direct 6D maximal normals + intersections of two exceptional cut-shadow rows; at most 40 exceptional parents. Packed bit s = ordinary Boolean point s of 6cube, x5 split coordinate, x0..4 others, x6 augmented reference."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
import numpy as np
from five7_cut_frontier import gen
P=Path(__file__).parent
E=list(combinations(range(6),2));N=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=np.int16)
def sid(v):
 return sum(1<<int(j)for j in np.flatnonzero(v))
def cutmasks():
 return [sid(N[:,i]^N[:,j]if j!=5 else N[:,i])for i,j in E]
@cache
def masks():
 # All native six-dimensional maximal non-origin hyperplanes: expand S6 on ordinary six coordinates.
 A=[];yy=np.array([[s>>i&1 for i in range(6)]for s in range(64)],dtype=np.int16);W=P.parent/'astra_clifton4/real_orbits6.tsv';
 for l in W.read_text().splitlines():
  d,*a,mm=map(int,l.split());v=np.array(list(set(permutations(a))),dtype=np.int16);h=np.packbits(v@yy.T==d,axis=1,bitorder='little').copy().view('<u8').ravel();A.extend(map(int,h))
 A=set(A);assert len(A)==223559
 cuts=set(cutmasks());exc=[g for g in A if(g&0xffffffff)in cuts];all0={g for g in A if(g&0xffffffff)not in cuts and(g&0xffffffff)};tiny=set()
 for g,h in combinations(exc,2):
  if(g&0xffffffff)==(h&0xffffffff):continue
  m=g&h
  if(m>>32)and m&0xffffffff:tiny.add(m)
 # For raw parents with no off-slab support, any cut-preserving 5D maximum is a valid upper mask. With any off-slab point, distinct maximum extension suffices as in the short proof.
 B,C,_=gen();tiny.update(sid(np.r_[False,a.astype(bool)])for a in B[~C.astype(bool)])
 all0.update(tiny);assert all((g&0xffffffff)not in cuts for g in all0);print('6D maxima',len(A),'cut-shadow exceptional',len(exc),'subtrace masks',len(tiny),'raw upper library',len(all0),flush=True)
 return np.array(sorted(all0),dtype=np.uint64),exc
if __name__=='__main__':masks()
