from itertools import combinations, combinations_with_replacement
from math import comb
def comp(n,k,p=()):
    if k==1: yield p+(n,);return
    for i in range(n+1):yield from comp(n-i,k-1,p+(i,))
I=range(7);S=[s for j in (1,2,3) for s in combinations(I,j)]
B=list(comp(5,7));assert len(B)==462
for b in B:
    hit=[s for s in S if sum(b[i] for i in s)==len(s)-1]
    assert sum((10,2,1)[len(s)-1] for s in hit)==60
    vals=[sum((-1)**(len(s)-(i in s)) for s in hit) for i in I]
    ty=tuple(sorted((v for v in b if v),reverse=True))
    coeff={ (5,):{0:-4,5:-6}, (4,1):{1:-10},(3,2):{3:-15,2:5,0:-5},(2,2,1):{1:-20} }.get(ty,{})
    assert vals==[coeff.get(v,0) for v in b]
n=0;A=[a for j in range(3) for a in comp(j,7)]
defects=list(combinations_with_replacement([s for s in S if len(s)==3],3))
defects +=[(s,t) for s in S if len(s)==2 for t in S if len(t)==3]
for e in defects:
    x=[sum((1 if len(v)==3 else -1) for v in e if i in v) for i in I]
    for a in A: assert len({(d+c)%5 for d,c in zip(x,a)})>1
    n+=1
assert n==8505
print('PASS: 462 weight-one columns and their sixth-level Walsh coefficients; 8505 surplus profiles x',len(A),'possible type-5 multiplicity vectors.')
