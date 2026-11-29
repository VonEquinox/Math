"""Classify all replacements of 3 equal 311 columns +3 cuts by 6 2111 on the five active labels; independent direct footprint check."""
from itertools import combinations,combinations_with_replacement,product,permutations
from collections import Counter
h=0;U=set(range(1,5));G=list(combinations(range(5),2));Q=[U-{i}|{0} for i in sorted(U)]+[U,U]
def H(s,j,O):return int(sum(((s>>i)^(s>>j))&1 for i in O if i!=j)==1)
def e(s,edge):i,j=edge;return ((s>>i)^(s>>j))&1
def fg(S,j):return [int(c[0]in S and c[1]in S)*(1 if j in c else -1)for c in G]
sol={};orinet=0
for o in product(*map(sorted,Q)):
 if o[-2]>o[-1]:continue
 orinet+=1;v=[fg(t,i)for t,i in zip(Q,o)];r=[3*(0 in edge)-sum(t[j]for t in v)for j,edge in enumerate(G)]
 if any(a<0 or a%4 for a in r)or sum(r)!=12:continue
 E=tuple(k for j,k in enumerate(G)for _ in range(r[j]//4));assert len(set(E))==3
 for s in range(32):assert 3*H(s,0,U)+sum(e(s,b)for b in E)==sum(H(s,j,t)for t,j in zip(Q,o))
 sol.setdefault(E,o)
reps=[[(2,3),(2,4),(3,4)],[(0,1),(0,2),(1,2)],[(0,1),(0,2),(0,3)],[(0,1),(0,2),(3,4)]]
full=set()
for E in reps:
 orb=set()
 for a in permutations(range(1,5)):
  p=(0,)+a;orb.add(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in E)))
 print('cuts',E,'orbit',len(orb),'centres',sol[tuple(sorted(E))]);assert not(full&orb);full|=orb
assert full==set(sol)and orinet==2560
print('all',orinet,'quartic-compatible orientation choices; realizable simple cut triples',len(sol),'checked on all 32 sign patterns')
