'''Independent golden-coordinate witness: a repeated oriented ray constrains four selected sources on six slots even in the absence of a shared-slot four-cycle.'''
from gale_joint_witness import load,explain,O
from reflection_search import vs
from itertools import combinations,permutations
from pathlib import Path
def main():
 C=(13,14,49,50);B=((1,0),(1,0),(-1,1),(0,-1),(-2,1),(0,-1))
 for c in C:
  I=[i for i in range(6)if c>>i&1];coef=[1 if not(c&48)or i>=2 else 2 for i in I]
  assert all(sum(t*B[i][d]for t,i in zip(coef,I))==0 for d in range(2))
 assert all(C[0]|C[1]|C[2]|C[3]==63 for _ in [0]);S=load(False);fac=[{i for i,h in enumerate(r)if h==O}for r in S];F=fac+[x&y for x,y in combinations(fac,2)if len(x&y)==2]
 cop={tuple(map(int,s.split()))for s in Path('/tmp/ico_grid.dat').read_text().splitlines()[1:]};best=None
 for V in combinations(range(30),4):
  if V in cop:continue
  for t in permutations(V):
   A=dict(zip(t,C));ok=True
   for f in F:
    u=0
    for i in t:
     if i in f:u|=A[i]
    if any(i not in f and A[i]&u==A[i]for i in t):ok=False;break
   if not ok:continue
   q=explain(30,A,False)
   if q is not None and not(q[0]or q[1]):best=t;break
  if best:break
 assert best;print('actual rank-two four-line quotient vectors',B,'selected circuits',C,'target indices',best,'all four span ambient affine three-space (skew chord lines); ordinary 4-point local/face/ownership tests pass.');explain(30,dict(zip(best,C)))
if __name__=='__main__':main()
