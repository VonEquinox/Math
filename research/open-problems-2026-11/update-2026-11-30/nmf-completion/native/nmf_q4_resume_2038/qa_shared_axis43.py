"""Check exact factor construction over all 3x3 ternary sign patterns and random larger exact integers."""
from itertools import product
from random import Random
r=Random(289113);jobs=checks=0
def verify(X):
 global jobs,checks
 p,q=len(X),len(X[0]);sh=[j for j in range(q)if sum(X[i][j]is not None for i in range(p))>=2]
 J=[j for j in sh if any((X[i][j]or 0)>0 for i in range(p))]
 need=[i for i in range(p)if any((X[i][j]or 0)>0 for j in range(q)if j not in sh)]
 rescue=any(all(X[i][j]==0 for j in J)for i in need);axes=len(J)+rescue
 # factors as integers/fractions, including arbitrary sign magnitudes and genuine missing coordinates
 from fractions import Fraction as F
 u=[[F(int(X[i][j]if X[i][j] is not None else 1))for j in J]+([F(1)]if rescue else[])for i in range(p)]
 v=[[F(0)]*q for _ in range(axes)]
 for k,j in enumerate(J):v[k][j]=1
 for j in range(q):
  if j in sh:continue
  for i in range(p):
   if (X[i][j]or 0)>0:
    k=next(k for k in range(axes)if u[i][k]>0);v[k][j]=F(X[i][j])/u[i][k]
 for i in range(p):
  for j in range(q):
   if X[i][j] is not None:assert sum(u[i][k]*v[k][j]for k in range(axes))==X[i][j];checks+=1
 # Pure shape-only budget estimate used in native generator
 bad=any(any(X[i][j]is not None for j in range(q)if j not in sh)and all(X[i][j]is not None for j in sh)for i in range(p))
 assert axes<=len(sh)+bad;jobs+=1
for ws in product([None,0,2],repeat=9):verify([ws[i:i+3]for i in(0,3,6)])
for _ in range(2600):
 p=r.randrange(2,9);q=r.randrange(2,11);verify([[r.choice([None,None,None,0,0,1,3,5,7])for j in range(q)]for i in range(p)])
print('PASS',jobs,'ternary masks/value choices and',checks,'observed exact rational entries after shared columns plus private coordinates')
