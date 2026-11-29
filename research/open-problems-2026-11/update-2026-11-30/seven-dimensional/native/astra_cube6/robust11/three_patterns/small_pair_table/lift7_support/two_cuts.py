"""A 16-plane true 6-cover in dim 6 uses >=2 actual cut sheets (with multiplicity). Direct finite verifier, primitive real native tables n=5,6. No floating/integer solver."""
from itertools import combinations,permutations,product
from pathlib import Path
import sys
from collections import Counter
G=set()
for l in Path(sys.argv[1]).read_text().splitlines():
 d,*s,_=map(int,l.split());G.add((d,tuple(sorted(s+[2*d-sum(s)]))))
assert len(G)==243
cut=(1,(0,0,0,0,0,1,1));t=[(3,(0,1,1,1,1,1,1)),(1,(-1,0,0,0,1,1,1)),(2,(0,0,0,1,1,1,1)),(1,(-1,-1,0,1,1,1,1)),(1,(-2,-1,1,1,1,1,1))]
z=lambda d,c:tuple(sum(sum(S)==d for S in combinations(c,j))for j in (1,2,3));fee=lambda l:60-sum(a*v for a,v in zip((5,1,3),l))
assert all(fee(z(d,c))>=(-20 if(d,c)==cut else 0)for d,c in G)
assert {H for H in G if H!=cut and fee(z(*H))<=14}==set(t)
assert [fee(z(*c))for c in t]==[0,0,0,0,5];S=[z(*c)for c in t]
st=[(2,10,20),(42,126,210)];kept={}
for a in product(range(16),range(16),range(16),range(16),range(3)):
 if sum(a)!=15:continue
 D=tuple(st[0][j]-st[1][j]+sum(x*l[j]for x,l in zip(a,S))for j in range(3))
 if min(D)>=0:kept[a]=D
assert len(kept)==4
for j,(d,c)in enumerate(t+[cut]):
 W={}
 for q in combinations(range(7),4):
  mask=sum(1<<i for i in q);W[q]=sum(1-2*((s&mask).bit_count()%2)for s in range(64)if sum(c[i]for i in range(6)if s>>i&1)==d)
 if j==1 or j==2:
  supp=tuple(i for i,v in enumerate(c)if v)
  assert W.pop(supp)==(-24 if j==1 else 24)and set(W.values())=={0}
 else:assert max(W.values())==[4,None,None,4,3,0][j]
for (a,b,c,d,e),D in kept.items():
 assert b>c and -24+4*a+4*d+3*e < -6-sum(D);print((a,b,c,d,e),'excess',D,'contradictory fourth Walsh bounds',-24+4*a+4*d+3*e,'<',-6-sum(D))
# If a noncut sheet can enlarge only to a cut, its intersection with this 5-cube is a proper affine section. Every 5-cube section avoids some vertex; XOR can place that vertex at the origin. Maximize thereafter in the original 5-cube chart.
sets=set()
for l in Path(sys.argv[2]).read_text().splitlines():
 d,*a,_=map(int,l.split())
 for c in set(permutations(a)):
  sets.add(tuple(s for s in range(32)if sum(c[i]for i in range(5)if s>>i&1)==d))
assert len(sets)==2629;mx=max(sum((5,1,3,3,1,5)[(s^i).bit_count()]for s in h)for h in sets for i in range(32));assert mx==40;print('PASS incl all 2629 extreme genuine 5-D traces ×32 vertex flips in a cut. ≥2 actual 6-D cut sheets. Not necessarily distinct.')
