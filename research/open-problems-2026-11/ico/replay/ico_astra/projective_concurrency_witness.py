"""A 2x3 candidate assignment on real vertices that satisfies *all* four-point coplanar necessities but is killed by three-chord concurrence."""
from refined_cnf import *
from reflection_search import vs
from construct_ico import sub,diff,dot,cross,add,U
from residual_screen import div
def find():
 H=Path('/tmp/ico_grid.dat').read_text().splitlines();qu={tuple(map(int,s.split()))for s in H[1:]};D=list(combinations(range(30),2));L=Path('/tmp/ico_chords30.dat').read_text().splitlines();I={frozenset((D[i],D[j])):c for s in L[1:]for i,j,c in [map(int,s.split())]}
 for pts in combinations(range(30),6):
  if not all(f in qu for f in combinations(pts,4)):continue
  for g in combinations(pts,3):
   h=tuple(x for x in pts if x not in g)
   from itertools import permutations
   for perm in permutations(h):
    ln=[tuple(sorted(x))for x in zip(g,perm)];X=[I[frozenset((a,b))]for a,b in combinations(ln,2)]
    if len({abs(x)for x in X})!=3:continue
    print('All six are distinct coplanar original vertices',pts,'row1',g,'row2',perm,'chords',ln,'pairwise projective intersection IDs',X)
    # Independent formula: intersection of affine chord lines directly, print homogeneous coordinates normalized to h=1 or canonical leading coordinate if at infinity.
    geom=[]
    for(a,b),(c,d)in combinations(ln,2):
     E=diff(vs[b],vs[a]);F=diff(vs[d],vs[c]);T=diff(vs[c],vs[a]);ij=next(((i,j,sub(mul(E[i],F[j]),mul(E[j],F[i])))for i,j in combinations(range(3),2)if mul(E[i],F[j])!=mul(E[j],F[i])),None)
     if ij is None:
      norm=next(z for z in E if z!=O);p=tuple(div(x,norm)for x in E)+(O,)
     else:
      i,j,det=ij;t=div(sub(mul(T[i],F[j]),mul(T[j],F[i])),det);p=tuple(add(v,mul(t,x))for v,x in zip(vs[a],E))+(U,)
     geom.append(p)
    assert len(set(geom))==3;print('distinct pairwise intersections as homogeneous Q(phi) points',geom);return
if __name__=='__main__':find()
