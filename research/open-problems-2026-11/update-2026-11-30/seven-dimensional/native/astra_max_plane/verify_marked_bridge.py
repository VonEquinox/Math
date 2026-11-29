from marked_bridge import extend,signed
from maximal_knapsack_calibration import calibrate, fixed_knapsack,determinant_mod
from verify_marked_moment_interpolation import recover
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import combinations
# The output Boolean matrix is computed independently from incoming sparse tight rows and its determinant from integer row elimination.
cases=[calibrate(*fixed_knapsack(2,[[1,-2],[2]])),calibrate(list(range(1,12)),51,9,128)]
tested=0
for C in cases:
 for M in (3,11,257):
  E=extend(C,M);D=E['denominator']
  for q in (1000003,1000033):
   assert determinant_mod(E,q)in{D%q,-D%q}
   for j,h in ((1,0),(3,2)):
    X=signed(E,j,h);assert sum(b<0 for b in X['numerators'])==1 and X['numerators'].count(1)==j
    assert determinant_mod(X,q)in{1,q-1};tested+=1
print('2 explicit calibrated cores x 3 scales x 2 primes x 2 unit/large paddings:',tested,'signed full-rank Boolean determinants + 12 preflip bridge determinants matched integer identities.',flush=True)
# Genuine signed hyperplanes. Compute weights in a different manner: elementary generating polynomials of base positives
# plus negative. For each degree, append the actual units. Binomial-basis reconstruction sees only actual w values.
D=6; base=[2,3,3,4,6,6,6,6,6]; n0=len(base);I=2
P=[Counter({0:1})]+[Counter()for _ in base]
for x in base:
 for s in range(n0,0,-1):
  for total,ct in P[s-1].items():
   if total+x<=D:P[s][total+x]+=ct
K=sorted({D-total for row in P for total,ct in row.items()if ct})
calls=0
def actual(j,h):
 global calls;calls+=1
 N=n0+j+h+1;counts=Counter({1:j});counts[2]+=h
 for i,row in enumerate(P):
  for z,ct in row.items():
   k=D-z
   if k<=j:counts[1+i+k]+=ct*comb(j,k)
 return sum(F(ct,z*comb(N,z))for z,ct in counts.items())
out=recover(I,K,n0,85,actual);assert out==2
print('One-negative geometric end-to-end counter:',calls,'unit-padded genuine hyperplane weights only, exact recovered two-subset target',out,'; deficits',K,flush=True)
# Independent geometric integration using a calibrated denominator-4 toy, then actual Boolean rank and actual raw layer interpolation.
C=dict(denominator=4,numerators=[1,1,1,1,3,2,2],rank_rows=[(0,4),(1,4),(2,4),(3,4),(0,1,2,3),(0,1,5),(5,6)],layer=2)
E=extend(C,2);assert determinant_mod(signed(E,3,1))in{1,1000002}
D=E['denominator'];base=E['numerators'];n0=len(base);P=[Counter({0:1})]+[Counter()for _ in base]
for x in base:
 for s in range(n0,0,-1):
  for total,ct in P[s-1].items():
   if total+x<=D:P[s][total+x]+=ct
K=sorted({D-total for row in P for total,ct in row.items() if ct})
brute=sum(base[i]+base[j]==D for i,j in combinations(range(n0),2));calls=0;out=recover(2,K,n0,90,actual);assert out==brute
print('Combined calibrated bridge + sentinel flip + genuine unit-padded weights:',calls,'full signed geometric queries, unique two-layer count',out,'confirmed by all',comb(n0,2),'original two-subsets.',flush=True)
