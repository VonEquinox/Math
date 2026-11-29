from fractions import Fraction as F
from math import comb
from itertools import combinations,product
from collections import Counter
def C(n,s):return comb(n,s)if 0<=s<=n else 0
for n in range(3,41):
 L=n-2;ys=[F(4*(L-s+1),(L+1)*(L+2))for s in range(1,L+1)];c=F(2,n);assert all(0<y<F(1,s)for s,y in enumerate(ys,1))
 assert c+sum(F(1,s)for s in range(1,L+1))==sum(F(1,s)for s in range(1,n+1))-F(1,n*(n-1))
 for t in range(L+1):
  old=new=F(0)
  for s,y in enumerate(ys,1):
   P=lambda u:F(C(t,u)*C(L-t,s-u),C(L,s))
   old+=P(1)/s;new+=(F(1,s)-y)*P(1)+y*(P(0)+P(2))/2
  assert old==bool(t) and new+c==1,(n,t)
print('PASS all t and both A colors in dimension 3..40 by direct hypergeometric formulas, not moment inversion.')
n=6;L=4;r=[]
for s in range(1,L+1):
 y=F(4*(L+1-s),(L+1)*(L+2))
 for T in combinations(range(2,6),s):
  for a in [0,-1,1]:
   z=[a,-a]+[int(j in T)for j in range(2,6)];w=(y/2 if a else F(1,s)-y)/C(L,s)*60;assert w.denominator==1;r+=[z]*int(w)
r += [[1,1,0,0,0,0]]*20
H={x:sum(sum(a*b for a,b in zip(x,row))==1 for row in r)for x in product((0,1),repeat=6)}
assert len(r)==145 and H[0,0,0,0,0,0]==H[1,1,0,0,0,0]==0 and Counter(H.values())=={0:2,60:62}
print('PASS 145 literal integral 6-cube planes preserve both specified holes and cover each remaining vertex exactly 60 times.')
