from itertools import product,combinations_with_replacement
from functools import reduce
from operator import xor
def form(i):return {(int(j==0),int(j==1),int(j==2))for j in range(3)if (i>>j)&1}
def mul(*args):
 v={(0,0,0)}
 for w in args:
  R=set()
  for x in v:
   for y in w:
    a=tuple(b+c for b,c in zip(x,y))
    if a in R:R.remove(a)
    else:R.add(a)
  v=R
 return v
def rank(v):u={0};[(u.update({t^v1 for t in u}))for v1 in []];return len(reduce(lambda s,i:s|{j^i for j in s},v,{0})).bit_length()-1
H=form(1);OK={}
for P0,Q0 in product(range(8),repeat=2):
 P,Q=form(P0),form(Q0);R=rank([1,P0,Q0])-1;E=mul(P,P)^mul(P,Q)^mul(Q,Q)
 for v in combinations_with_replacement(range(1,8),3):
  m=[form(t)for t in v];S=reduce(xor,m)
  f=mul(H,S,S)^mul(H^S,E)^mul(P,Q,P^Q)^mul(*m)
  if any(z[0]<=1 for z in f):continue
  OK[R]=OK.get(R,0)+1
  assert rank([1,*v])<=2
  if not R:assert v==(1,1,1)
  if R==2:assert 1 not in v and len({i&6 for i in v})==1
print('PASS through A¹:',OK)
