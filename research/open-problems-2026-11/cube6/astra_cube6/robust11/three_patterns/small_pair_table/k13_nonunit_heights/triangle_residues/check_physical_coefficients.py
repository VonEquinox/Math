"""Independent native integer generation for pointwise 128-sum Fourier pruning (no prior files)."""
from itertools import combinations,permutations
from collections import defaultdict,Counter
N=7;full=127;Q=[sum(1<<i for i in x)for x in combinations(range(N),4)];E=[sum(1<<i for i in x)for x in combinations(range(N),2)];S=[full^(1<<i)for i in range(N)]
def sign(x,y):return -1 if (x&y).bit_count()%2 else 1
def kernel(c):
 V=[s for s in range(128)if sum(a for i,a in enumerate(c)if s>>i&1)==1]
 return [sum(sign(s,m)for s in V)for m in S+Q+E]
ZZ=defaultdict(list);ct=[]
for ty,raw in enumerate(((-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),(0,0,0,0,0,1,1))):
 cols=sorted(set(permutations(raw)));ct.append(len(cols))
 for a in cols:
  w=kernel(a);s6=w[:7];s4=w[7:42];s2=w[42:];supp=sum(1<<i for i in range(7)if a[i])
  if ty in (3,5,6):assert s6==[0]*7
  if ty==3:assert sorted(v for v in s4 if v)==[-32,-16,-16,-16,-16]
  if ty==4:ZZ[a.index(0)].append((s6,s4))
  if ty==5:assert s4==[-48*int(t==supp)for t in Q]
  if ty==6:assert s4==[0]*35 and s2==[-64*int(t==supp)for t in E]
for i,Z in ZZ.items():
 assert len(Z)==15 and all(q[0]==Z[0][0]for q in Z)
 for j in range(35):assert len({q[1][j]%16 for q in Z})==1
assert ct==[7,42,42,105,105,140,21] and sum(ct)==462
print('PASS native 462 entire integer column table:',ct)
print('221 zero owner fixes six-order vector, all fourth-order coefficients fixed mod16 per zero owner')
print('311 fourth spectrum {-32,4x-16}; 2111=-48 support, true cuts -64 at their edge')
