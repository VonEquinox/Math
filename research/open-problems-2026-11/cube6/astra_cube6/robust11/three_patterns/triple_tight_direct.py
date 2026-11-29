"""A separate exhaustive check: choose a basis INSIDE each true five-cover's tight set and test roots there, not by a global catalogue of allowable masks."""
from itertools import combinations,permutations,product
from functools import lru_cache
from collections import Counter
from math import prod
v=[None]+[tuple((s>>i)&1 for i in range(4))for s in range(1,16)]
pm=[(p,(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4)))for p in permutations(range(4))]
def det(T):return sum(u*prod(T[i][p[i]]for i in range(4))for p,u in pm)
def adj(T):
 d=det(T);assert d
 return [[det([[int(j==i) if c==b else T[j][c]for c in range(4)]for j in range(4)]) for i in range(4)]for b in range(4)]
norm={};bases=[]
for I in combinations(range(1,16),4):
 T=[v[i]for i in I];D=det(T)
 if not D:continue
 bases.append(I);A=adj(T);c=list(map(sum,A));mask=sum(1<<(i-1)for i in range(1,16)if sum(x*y for x,y in zip(v[i],c))==D);norm[mask]=(D,c)
assert len(bases)==940
sheets=sorted((x for x in norm if not any(x!=y and x&y==x for y in norm)),key=lambda x:(-x.bit_count(),x))
assert len(sheets)==95;all15=32767;proj={(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0)}
@lru_cache(None)
def possible(tight):
 V=[s for s in range(1,16)if tight>>(s-1)&1];S=set(V);I=max(bases,key=lambda z:len(set(z)&S));J=tuple(s for s in I if s in S)+tuple(s for s in I if s not in S);rk=len(set(I)&S);T=[v[s]for s in J];D=det(T);A=adj(T)
 if not rk:return True
 L=[[sum(x*y for x,y in zip(v[s],j))for j in zip(*A)]for s in V]
 assert all(all(not x for x in row[rk:])for row in L)
 for o in product(sorted(proj),repeat=rk-1):
  G=((-1,0),)+o;ok=True
  for row in L:
   t=tuple(sum(row[j]*G[j][c]for j in range(rk))for c in range(2))
   if not any(t==(D*a,D*b)for a,b in proj):ok=False;break
  if ok:return True
 return False
assert possible((1<<0)|(1<<1)) and not possible(all15)
cnt=Counter();kept=Counter()
def dfs(start,depth,one,two,three):
 if depth==5:
  if two==all15:cnt['covers']+=1;t=all15^three;kept[t]+=1
  return
 if depth==4 and(one!=all15 or(all15^two).bit_count()>8):return
 for i in range(start,len(sheets)):
  h=sheets[i];dfs(i,depth+1,one|h,two|(one&h),three|(two&h))
dfs(0,0,0,0,0);good=[t for t in kept if possible(t)]
assert cnt['covers']==167 and not good
print('PASS from integer geometry',len(sheets),'true affine four-dimensional traces;',cnt['covers'],'five-row multiset two-covers;',len(kept),'distinct tight sets; direct root assignments accepted',len(good))
