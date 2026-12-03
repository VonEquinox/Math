from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'n10_odd_near_star'
L=Counter();W=[120,28,7,3,2];assert (D/'full.log').read_text().count('DONE q ')==55
for t in D.glob('o_*.txt'):
 for row in t.read_text().splitlines():
  d,w,*a=map(int,row.split());l=[sum(sum(x)==d for x in combinations(a,k))for k in range(1,6)]
  assert d==1 and sum(a)==2 and sum(x*y for x,y in zip(W,l))==w and w==2124-132*(a.count(1)-3)
  L[w]+=1
for q in range(11):
 a=[1]*q+[2-q]+[0]*(10-q)
 if a.count(1)!=q or a.count(0)!=10-q:continue
 l=[sum(sum(x)==1 for x in combinations(a,k))for k in range(1,6)];w=sum(x*y for x,y in zip(W,l))
 if w>=1722:L[w]+=1
assert L=={2124:1,1992:2,1860:3,1728:5}
assert 8*2124+3*1268+2*820+2*611==23658<23716
assert 7*2124+6*1268+2*611==23698<23716
print('PASS 55 CRT strata and all one-outsider strata; profiles',dict(sorted(L.items(),reverse=True)))
