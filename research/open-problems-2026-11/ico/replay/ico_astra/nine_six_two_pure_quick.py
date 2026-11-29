"""If two doubled directions exist, one pure and one mixed, and exactly six unordered collinear native triples, use actual >=11 short circuits. Classify a unique four-line (if any) by all local rank-two oriented orders before imposing the remaining two triples' separate upper bound."""
from itertools import combinations,permutations,product
from collections import Counter
from pathlib import Path

def four():
 # Four rich points have projective rank2. Over this line the sign coding (positive/negative) has a total slope order. Every nonzero vector in a projective chart can be normalized to (+-1,+-t). Fix an order and choose independent signs: cyclic relabels/free labeling harmless.
 from functools import lru_cache
 R=Counter();F=list(range(4));outside=list(range(4,9));trip=list(combinations(range(9),3));inside=list(combinations(F,3));edges=[b for b in trip if len(set(b)&set(F))<=1];poss=[]
 @lru_cache(None)
 def qq(a,b):
   q=0
   for signs in product((0,1),repeat=4):
    insideN=0
    for e in inside:
     i,j,k=e
     cand={signs[b]}if b in e else{0}
     for t in cand:
      s=[t if g==b else signs[g]for g in (i,j,k)]
      if s[0]==s[2]!=s[1]:insideN+=(1+int(a in e))*(1+int(b in e))
    q=max(q,insideN)
   return q
 for E1,E2 in combinations(edges,2):
  if len(set(E1)&set(E2))>=2:continue
  for a,b in permutations(range(9),2):
   # A pure doubled vertex contributes at most2 for a given simple triple; mixed b only1 (two actual directions, unique possible positive relation). When b absent, signs can be treated separately.
   ext=sum((1+int(a in e))*(1+int(b in e))for e in (E1,E2));q=0
   q=qq(a,b)
   h=ext+q;R[h]+=1
   if h>=11 and not(set(E1)&set(E2)&set(F)):poss.append((E1,E2,a,b,q,ext))
 print('four rich plane plus two separate simple projective triples, pure+mixed max alternative upper',R,'high cases',len(poss),flush=True)
 return poss
if __name__=='__main__':
 H=four();print('high samples',H[:12],flush=True)
