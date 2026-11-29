"""Exact rank-four proper-flat test inside every 5D maximal unit sheet; determinants via integer permutation expansion."""
from itertools import permutations,combinations
import math
def parity(p):return (-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))
sg=[(s,parity(s))for s in permutations(range(4))]
def nrm(A):return [(-1)**i*sum(z*math.prod((r>>[v for v in range(5)if v!=i][j])&1 for j,r in zip(g,A))for g,z in sg)for i in range(5)]
W={v:(12,3,2)[min(v.bit_count(),6-v.bit_count())-1]for v in range(1,32)}
for b,q in zip([(4,0,0,0,0,0),(3,1,0,0,0,0),(2,2,0,0,0,0),(2,1,1,0,0,0),(1,1,1,1,0,0)],(48,48,48,45,40)):
 V=[v for v in W if sum((1-b[i])*(v>>i&1)for i in range(5))==1];D=[]
 for S in combinations(V,4):
  n=nrm(S)
  if any(n):D.append(sum(W[v]for v in V if not sum(u*(v>>j&1)for j,u in enumerate(n))))
 assert max(D)==q;print('unit b',b,'point count',len(V),'max proper linear subflat price',q)
