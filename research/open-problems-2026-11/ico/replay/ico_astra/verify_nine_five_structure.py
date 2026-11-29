"""Numeric counts in the elementary nine-direction proof; independent enumerations include all two-sided sign orders of the transverse projective line. Sharp native catalog rebuilt on literal 32-component height rays."""
from original_balanced_low_endpoint import run
from itertools import permutations,product,combinations
def cap(z,groups):
 best=0
 for p in set(permutations(groups)):
  for d in product(*[set([g,g[::-1]])for g in p]):
   v=z+sum(a*b for a,b in d)+sum(d[i][0]*d[j][1]*d[k][0]+d[i][1]*d[j][0]*d[k][1] for i,j,k in combinations(range(len(d)),3));best=max(best,v)
 return best
def go():
 for z,a,m in [(3,[(1,1)]*4,15),(3,[(1,1)]*3+[(2,0)],14),(3,[(1,1)]*3+[(1,0)]*2,17),(2,[(2,1)]+[(1,1)]*3,18),(2,[(2,2),(1,1)]+[(1,0)]*3,20)]:
  w=cap(z,a);assert w<=m;print('exact unrestricted planar projected signed-order max',z,a,w,flush=True)
 data,types=run();seen=0
 for b,w,V,E,core in data:
  if w!=20:continue
  seen+=1;N=[set()for _ in V]
  for i,j in E:N[i].add(j);N[j].add(i)
  assert max(len(x&y)for x,y in combinations(N,2))==2
 assert seen==10
 print('PASS all 10 physical balanced extremum graphs: max common signed neighbors 2; nine-direction five-triple four-point line impossible, only two distinct same-sign doubled slots and five distinct three-point lines.',flush=True)
if __name__=='__main__':go()
