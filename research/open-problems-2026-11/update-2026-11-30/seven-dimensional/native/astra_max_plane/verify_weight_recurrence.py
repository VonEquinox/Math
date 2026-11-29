"""Direct rational validation of the unique-big-coefficient ballot recurrence and fourth-weight orbit classification."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
from collections import Counter
import csv,math
@lru_cache(None)
def phi(p,negative):
    t=sum(negative)-p;m=p+len(negative);assert t>=0
    if not t:return Q(1,p+1)
    z=(m+1)*phi(p+1,negative)
    for a,c in Counter(negative).items():
        if a<t:
            x=list(negative);x.remove(a)
            z-=c*phi(p+1,tuple(x))
    return z/(p+1)
def direct(p,ng):
    a=[1]*p+[-x for x in ng];m=len(a);w=Q()
    for s in range(1<<m):
        if sum(v for i,v in enumerate(a) if s>>i&1)==1:
            k=s.bit_count();w+=Q(1,k*math.comb(m,k))
    return 1-w
def main():
    cnt=0
    for p in range(1,6):
        for q in range(1,5):
            for a in combinations_with_replacement(range(1,6),q):
                if sum(a)<p:continue
                assert phi(p,a)==direct(p,a)
                cnt+=1
    orbit=0
    for row in csv.DictReader(Path(__file__).with_name('orbits_n6.csv').open()):
        b=int(row['positive_denominator']);nums=list(map(int,row['sorted_numerators'].split()));w=Q(int(row['weight_num']),int(row['weight_den']))
        if b!=1:continue
        d=nums+[2-sum(nums)];big=[x for x in d if x>1]
        if len(big)==1:
            a=tuple(sorted(-x for x in d if x<0));p=sum(x==1 for x in d)
            assert 1-w==phi(p,a);orbit+=1
        if w==Q(3,4):
            assert big==[2] and d.count(1)==3 and all(x>=-2 for x in d)
    print(f'{cnt} arbitrary integer walks and {orbit} maximal six-dimensional orbit representatives checked exactly.')
if __name__=='__main__':main()
