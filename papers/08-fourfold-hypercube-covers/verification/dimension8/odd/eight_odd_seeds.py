from pathlib import Path
from itertools import combinations
D=Path(__file__).parent
with(D/'n8_odd_model.txt').open()as f:
 lam=list(map(int,f.readline().split()));hs=[f.readline()for _ in lam];n=int(f.readline());auto=[list(map(int,f.readline().split()))for _ in range(n)]
T={};qq=0
for x in(D/'n8_odd_high.txt').read_text().splitlines():
 r,k,*t=map(int,x.split());assert k==6;T[tuple(t)]=r
assert len(T)==38868
def ct(t):return min(tuple(sorted(v^x for v in t))for x in t)
seeds=[];seen=set()
for t in sorted(T):
 if t in seen:continue
 seeds.append(t);r=T[t]
 for p in auto:
  m=ct([p[x]for x in t]);assert m in T and lam[T[m]]==p[lam[r]];seen.add(m)
print('seed orbits',len(seeds))
with(D/'n8_odd_seeds.txt').open('w')as f:
 print(len(seeds),file=f)
 for t in seeds:print(*t,file=f)
