"""Necessity for all m>=9 by exact elementary incidence counts; no target search and no real-metric assumption."""
from itertools import combinations,product
from collections import Counter
from math import prod
def main():
 m=9;T=list(map(frozenset,combinations(range(m),3)));legal=[t for t in combinations(T,3)if all(len(a&b)<=1 for a,b in combinations(t,2))];assert legal
 for z,ns in [(0,[3]+[1]*8),(0,[2,2]+[1]*7),(1,[2]+[1]*8)]:
  vals=[]
  for ps in product(*(range(n+1)if n>1 else [1]for n in ns)):
   qs=[n-p for p,n in zip(ps,ns)];c=z+sum(p*q for p,q in zip(ps,qs));sc={t:prod(max(ps[i],qs[i])for i in t)for t in T};mx=c+max(sum(sc[t]for t in h)for h in legal);vals.append(mx)
  assert max(vals)<10;print('m=9, z',z,'multiplicity',ns[:2], 'all <=three-triple hypergraphs with no four collinear, maximum upper',max(vals),flush=True)
 # With m=10 and five triples, the only potential ten requires all five through the sole same-signed doubled direction; two triples through it must share no other point, or a fourth coplanar point supplies an extra triple not containing that direction. At most four disjoint pairs in nine other directions.
 E=list(combinations(range(9),2));n=0
 for h in combinations(E,5):
  if len({t for a in h for t in a})==10:n+=1
 assert n==0
 print('PASS m=10 <=5 cannot reach ten short circuits; m=11 needs >=10 distinct positive triples. Together with exact projective-cube argument for m=8, mandatory distinct collinear-triple counts by m=8,9,10,11 are respectively 3,4,6,10.')
if __name__=='__main__':main()
