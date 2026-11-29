"""Fully symbolic finite contraction profile for original weight-one rows; no solver needed."""
from itertools import combinations_with_replacement
from collections import Counter
Z=Counter()
for f in combinations_with_replacement(range(7),5):
 c=tuple(1-f.count(i)for i in range(7));C=(c[0]+c[2],c[1],*c[3:]);assert sum(C)==2
 d=60-sum((0,12,3,2)[min(s.bit_count(),6-s.bit_count())]for s in range(32)if sum(C[j]for j in range(5)if s>>j&1)==1)
 if min(c[0],c[2])!=1:assert d==0;continue
 z=tuple(sorted((1-i for i in c if 1-i),reverse=True));Z[z,d]+=1
spec={( (5,),12):5, ((4,1),15):20,((3,2),15):20,((3,1,1),20):30,((2,2,1),20):30,((2,1,1,1),30):20,((1,1,1,1,1),60):1};assert Z==spec
print('PASS exhaustive 462 true unit rows, 336 retained units, exactly 125 nontrivial shared-positive rows of losses',dict(sorted(Z.items())),'plus one selected crosscut with empty restriction. residual budget =',26*60-11*137)
