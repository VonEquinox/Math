"""One exceptional 6-support profile: use E4=0 and quartic pair capacities; ranks exact over F127 is enough for a lower bound."""
from seven_six_paired_fourier import go,T,I4
from itertools import combinations
from collections import Counter
from sympy import Matrix
P=[sum(1<<i for i in u)for u in combinations(range(8),2)];M=Matrix([[(-1)**((s&p).bit_count())for p in P]for s in T]);K=M.T.nullspace();print('even balanced signed pair evaluation rank',M.rank(), 'codim',len(K))
for y,o in go(6):
 ma=[max(s+t for s,t in v)for v in o];assert sum(ma)==15
 n=0
 for i,f in enumerate(ma):
  if f==0:continue
  z=ma.copy();z[i]-=1;v=[[q for q in l if sum(q)==ss]for l,ss in zip(o,z)];assert all(len(q)==1 for q in v);q=[h[0]for h in v];x=[a for a,b in q]+[b for a,b in q];assert sum(x)==14
  V=[8*(6-sum(sum(b[j]for j in range(8)if s>>j&1)==sum(b)//2 for b in y))-3*16+3*sum(z*(-1)**((s&t).bit_count())for z,t in zip(x,I4)) for s in T];
  if not any(vec.dot(Matrix(V))for vec in K):n+=1;print('survive',i)
 print('balanced survivors',n,'/15')
