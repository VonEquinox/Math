"""Independent direct finite checks for the contraction and sharp fractional formula. No numerical tolerance, and not used as a premise in the proof."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import factorial
from pathlib import Path
import csv,random
D=Path(__file__).resolve().parent
@cache
def L(n,q):return Q(factorial(q-1)*factorial(n-q),factorial(n))
@cache
def weight(d):
 n=len(d)-1;assert sum(d)==2;return sum((L(n,q) for q in range(1,n+1) for I in combinations(d[:-1],q) if sum(I)==1),Q(0))
def W(p):return Q(p,p+3)+Q(3*((p+2)**2//4)-int(p%4==2),(p+1)*(p+2)*(p+3))
def BB(p,t,j,l):
 if not 0<=l<=p:return Q(0)
 return Q(factorial(l+j-1)*factorial(p-l+t-j-1)*factorial(p),factorial(l)*factorial(p-l)*factorial(p+t-2))
def main():
 rng=random.Random(7361);con_count=eval_count=0
 for n in range(3,10):
  for it in range(100):
   den=rng.randrange(1,6);v=tuple(Q(rng.randrange(-4,7),den) for _ in range(n));d=tuple(sorted(v+(Q(2)-sum(v),)));w=weight(d)
   for j in range(n+1):
    tot=Q(0)
    for i in range(n+1):
     if i!=j:tot+=weight(tuple(sorted([x for k,x in enumerate(d) if k not in (i,j)]+[d[i]+d[j]])))
    assert tot==n*w-(d[j]==1),(d,j,w,tot);con_count+=1
   if sum(x.denominator>1 for x in d)>=4:assert w<=W(n-3);eval_count+=1
 for p in range(1,18):
  for t in range(4,11):
   for j in range(2,t-1):
    for l in range(p+1):
     assert BB(p,t,j,l)==Q(l+j-1,p+t-2)*BB(p-1,t,j,l-1)+Q(p-l+t-j-1,p+t-2)*BB(p-1,t,j,l)
 for n,table in [(6,D/'orbits_n6.csv'),(7,D/'seven_augmented_orbits.tsv')]:
  counter=Counter()
  for row in csv.DictReader(table.open(),delimiter=',' if n==6 else '\t'):
   if n==6:
    dn=int(row['positive_denominator']);a=[Q(int(x),dn) for x in row['sorted_numerators'].split()];d=tuple(sorted(a+[2-sum(a)]));w=Q(int(row['weight_num']),int(row['weight_den']));sz=int(row['labeled_orbit_size'])
   else:
    dn=int(row['denominator']);d=tuple(Q(int(x),dn) for x in row['sorted_augmented_numerators'].split());w=Q(int(row['weight_times_5040']),5040);sz=int(row['labeled_size'])
   if dn==1:continue
   assert w<=W(n-3)
   if w==W(n-3):
    assert sum(z.denominator==2 for z in d)==4 and d.count(1)==n-3;counter[d]+=sz
  print('n',n,'max fractional weight',W(n-3),'augmented normal classes',len(counter),'labelled',sum(counter.values()))
 print('exact contraction equalities',con_count,'direct fractional weights',eval_count,'recurrence checks PASS')
if __name__=='__main__':main()
