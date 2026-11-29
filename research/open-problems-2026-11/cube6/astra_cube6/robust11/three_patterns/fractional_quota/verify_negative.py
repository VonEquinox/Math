"""Exact constant 7/40. Every listed d=1 normal is in augmented coordinates, first two on marked pair; no optimizer/imported catalogue."""
from itertools import combinations,permutations
from fractions import Fraction as F
from math import comb
S=[(0,j)for j in range(1,5)]+[(1,j)for j in range(3)]+[(2,0)];D=[5,10,10,5,2,10,20,2];w=[-4,-1,6,-11,16,0,0,0]
def gens(rem,vals):
 if len(vals)==6:yield (*vals,1-rem);return
 for z in range(rem+1):yield from gens(rem-z,(*vals,1-z))
R=list(gens(5,()));assert len(R)==462;tested=0
for c in R:
 if (c[0]==1)+(c[1]==1)!=int(c[0]+c[1]==1):continue
 X=[sum(sum(c[i]for i in A+B)==1 for A in combinations(range(2),a)for B in combinations(range(2,7),j))for a,j in S];assert sum(a*b for a,b in zip(w,X))<=40*(sum(x<0 for x in c)>=2);tested+=1
assert sum(a*b for a,b in zip(w,D))==7
U=[([1,0,1,1,1,1,-3],F(1,20)),([1,0,1,1,1,-1,-1],F(7,40)),([1,0,1,1,0,0,-1],F(21,20)),([1,0,1,0,0,0,0],F(29,40)),([0,-1,1,1,1,0,0],F(29,60))]
y=[F(0)]*64
for c,v in U:
 assert sum(c)==2 and max(c)<=1
 for a in permutations(range(2)):
  for b in permutations(range(2,7)):
   u=[c[i]for i in a+b]
   for s in range(64):y[s]+=v*int(sum(u[i]for i in range(6)if s>>i&1)==1)/240
assert y==[0,1,1,2]+[1]*60 and sum(v for c,v in U)==F(149,60)and sum(v for c,v in U if sum(x<0 for x in c)>=2)==F(7,40)
print('PASS signed dual on',tested,'admissible labelled unit columns plus ordinary raw 64-point primal; sharp two-negative mass 7/40.')
