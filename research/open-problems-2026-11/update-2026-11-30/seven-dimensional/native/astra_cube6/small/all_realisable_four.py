"""All real hyperplane traces (including proper subtraces) in a 4D Boolean cube.
Set S is a trace iff aff(S) contains neither zero nor any omitted cube vertex,
and has dimension at most 3 (a generic real extension then misses all other points).
Use augmented 0/1 vectors: every square minor has absolute value < 5^(5/2)<257,
so modulo 257 rank agrees with real rank for EVERY minor in the finite test.
"""
from itertools import combinations
from collections import Counter
import sys
E=list(combinations(range(5),2));vs=[1<<i for i in range(5)]+[(1<<i)|(1<<j) for i,j in E];xs=[(v^31 if v&16 else v) for v in vs]+[0];rows=[tuple([1]+[x>>i&1 for i in range(4)]) for x in xs]
def reduce(y,B):
 y=list(y)
 for i,b in B:
  if y[i]:
   c=y[i];y=[(q-c*r)%257 for q,r in zip(y,b)]
 return y
def build(ids):
 B=[]
 for j in ids:
  y=reduce(rows[j],B)
  if not any(y):return None
  i=next(h for h in range(5) if y[h]);k=pow(y[i],-1,257);b=[x*k%257 for x in y]
  # RREF pivot order; eliminate the new pivot from earlier vectors too.
  B=[(p,[(x-a[i]*z)%257 for x,z in zip(a,b)]) for p,a in B];B.append((i,b));B.sort()
 return B
C={0:0}
for k in range(1,5):
 for ss in combinations(range(15),k):
  bb=build(ss)
  if bb is None or not any(reduce(rows[-1],bb)):continue
  m=sum(1<<j for j in range(15) if not any(reduce(rows[j],bb)))
  assert m not in C or C[m]==k;C[m]=k
by=Counter(C.values());assert by[4]==95
if __name__=='__main__':
 print('valid real spatial traces by augmented affine rank',dict(sorted(by.items())))
 if len(sys.argv)>1:open(sys.argv[1],'w').write('\n'.join(str(t) for t in sorted(C))+'\n')
