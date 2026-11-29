"""Directly verify exact affine formulas against all 56 native nonconstant even moments for 700 random integer targets on seven labels."""
from itertools import combinations, permutations
from random import Random
rng=Random(893);P=[i for i in range(128)if 0<i.bit_count()<=3];edge=[i for i in P if i.bit_count()==2];tri=[i for i in P if i.bit_count()==3];shapes=[(-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),(0,0,0,0,0,1,1)];cols=[]
for k,a in enumerate(shapes):
 for v in sorted(set(permutations(a))):cols.append((k,[int(sum(v[i]for i in range(7)if s>>i&1)==1)for s in P]))
w={s:[(-1)**((s&u).bit_count())for u in P]for s in edge+[127^a for a in tri]};ix={s:i for i,s in enumerate(P)}
for it in range(700):
 y=[0]*63;H=[0]*63
 for j in range(27):
  k,f=rng.choice(cols);y=[x+b for x,b in zip(y,f)]
  if k in (0,1,2,4):H=[x+b for x,b in zip(H,f)]
 T={a:0 for a in tri};C=rng.randrange(24)
 for _ in range(C):T[rng.choice(tri)]+=1
 base=y[:]
 for s in tri:base[ix[s]]-=T[s]
 wh=lambda Q,f:sum(a*b for a,b in zip(f,w[Q]));t={i:sum(d for a,d in T.items()if (1<<i)&a)for i in range(7)};u={e:sum(d for a,d in T.items()if a&e==e)for e in edge};E={e:v%2 for e,v in u.items()};m={e:(v-E[e])//2 for e,v in u.items()}
 def ds(a):return sum(t[i]for i in range(7)if a>>i&1)
 assert all(sum(m[e]for e in edge if e>>i&1)==t[i]-sum(E[e]for e in edge if e>>i&1)//2 for i in range(7))
 for e in edge:
  z=wh(e,H)-wh(e,y);h=wh(e,H)-wh(e,base)-C+2*ds(e)-4*E[e];assert z%8==h%8==0 and z//8==h//8-m[e]
 for a in tri:
  q=127^a;es=[e for e in edge if a&e==e];z=wh(q,H)-wh(q,y);h=wh(q,H)-wh(q,base)+C-2*ds(a)+4*sum(E[e]for e in es);assert z%8==h%8==0 and z//8==h//8+sum(m[e]for e in es)-T[a] and z>=0
print('PASS 700 planted true systems of 27 planes; 14,700 raw second and 24,500 raw fourth coefficient formulas; all local integer capacities checked, not used as an impossibility proof.')
