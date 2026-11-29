"""No AB projective line, two pure double directions, all ten short circuits used: source decomposes three complete chord pairs from one physical exterior pencil plus two from the other. Contract along each direction for two complementary genuine native stress supports, FOUR- and SIX-element. Works even for a B-pole that has only two chords (no use of degree>=3 catalogue on this side)."""
from nine_four_split_stress import Krows,group,h,Matrix,combinations
from original_balanced_real import ref
from itertools import permutations,product
from functools import lru_cache
from collections import Counter
import json
def go():
 G=group();K=Krows();V=[[tuple(v)for v in p]+[(1,0)]for p in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']]
 @lru_cache(None)
 def canonical(t):return min(tuple(sorted(g[j]for j in t))for g in G)
 @lru_cache(None)
 def cyclic0(s):
  A=Matrix([K[i]for i in s]).T;v=A.nullspace();return all(any(q[j]for q in v)for j in range(len(s)))
 def cy(s):return cyclic0(canonical(tuple(sorted(s))))
 T=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,nn=map(int,next(T).split());s3=set();three=[]
 for pp in range(n):
  a=list(map(int,next(T).split()));P=[(i,x)for i,x in enumerate(a[5:])if i<x]
  for ac in combinations(P,3):
   w=tuple(sorted(j for p in ac for j in p))
   if not cy(w):continue
   s3.add(w);three.append((w,ac))
 from native_four_defect_orbits import get
 D=[(d,np,r)for d,np,r in get()if len(ref([V[j]for j in d])[0])==3];u={};base=set();dummy=123
 for d,ss,rank in D:
  for pp,ac in three:
   if set(d)&set(pp):continue
   w=tuple(sorted((*d,*pp)));cw=canonical(w);base.add(cw)
   # Distinct paired chords of a convex quadrilateral have exactly two exterior pairings (not the diagonals).
   # For pruning one may even allow all three; later a labelled finite/ideal check will restore actual exterior necessity.
   s0=[(d[0],d[i])for i in range(1,4)]
   for b1 in s0:
    b2=tuple(j for j in d if j not in b1);ca=canonical(tuple(sorted(pp)));key=(cw,)
    u.setdefault(cw,set()).add((pp,ac,tuple(sorted((b1,b2))),rank))
 print('three disjoint A-pairs cyclic sets',len(s3),'labelled literal across 257 true centers',len(three),'eligible coplanar genuine B4',D,'union native 10set orbits',len(base),flush=True)
 (h/'nine_five_disjoint_basic_tens.dat').write_text(''.join(' '.join(map(str,x))+'\n'for x in sorted(base)));return u
if __name__=='__main__':go()
