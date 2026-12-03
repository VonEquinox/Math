"""Exact 128-case physical slope residue calculation. No dependencies."""
from itertools import combinations, product
from collections import Counter

def e2(v, skip=-1):
    return sum(v[i]*v[j] for i,j in combinations(range(5),2) if skip not in (i,j))
def e3(v):
    return sum(v[i]*v[j]*v[k] for i,j,k in combinations(range(5),3))
counts=Counter()
for a,b,c,l,y,s,v in product((1,3),(1,3),(1,3),(0,2),(0,2),(1,3),(0,2)):
    C=[1,a,b,c,l]; K=[0,y,1,s,v]
    if (1+a+l)%4: continue
    ec=[e3(C),sum(K[j]*e2(C,j) for j in range(5)),
        sum(C[j]*e2(K,j) for j in range(5)),e3(K)]
    if any(x%4 for x in ec):continue
    I=sum(C)*sum(K)-sum(x*y for x,y in zip(C,K))
    if I%4:continue
    counts[l]+=1
print(dict(counts));assert counts=={2:4}
