from real_rays import *
from original_eleven_cone_game import A
from collections import defaultdict,Counter
from itertools import combinations
Q,_=data0();S=list(zip(*Q))
D=defaultdict(list)
for i,j in combinations(range(30),2):
 x=tuple(sub(a,b)for a,b in zip(S[i],S[j]))
 y=tuple(neg(a)for a in x)
 if y<x:x=y;i,j=j,i
 D[x].append((i,j))
print('equal native difference multiplicity spectrum',dict(Counter(map(len,D.values()))),flush=True)
def raw(z):return tuple(sumq(mul((a,0),b)for a,b in zip(row,z)if a)for row in A)
Z=[]
for d,I in D.items():
 if len(I)<3:continue
 a=tuple(x if sign(x)>0 else O for x in d);b=tuple(neg(x)if sign(x)<0 else O for x in d)
 r=raw(a);assert r==raw(b)
 if any(r) and r!=(O,)*30:Z.append((I,len([x for x in r if x!=O])))
print('multiplicity not globally balanced from true split',Z[:12],len(Z),flush=True)
print('example two-rows',next((I for I,n in Z),None),flush=True)

P0=[(0,7),(28,1),(20,6),(27,17)]
d=tuple(sub(a,b)for a,b in zip(S[P0[0][0]],S[P0[0][1]]))
x=tuple(q if sign(q)>0 else O for q in d)
y=tuple(neg(q)if sign(q)<0 else O for q in d)
assert raw(x)==raw(y) and any(raw(x))
for a,b in P0:
 w=tuple(u if sign(sub(u,v))<=0 else v for u,v in zip(S[a],S[b]))
 assert all(sign(q)>=0 for q in w)
 assert tuple(sumq((p,q))for p,q in zip(x,w))==S[a]
 assert tuple(sumq((p,q))for p,q in zip(y,w))==S[b]
 assert raw(w)==tuple(map(neg,raw(x)))
print('PASS exact Q(phi) genuinely uncalibrated source witnesses of sharp 2x3=6 and 2x4=8',flush=True)
