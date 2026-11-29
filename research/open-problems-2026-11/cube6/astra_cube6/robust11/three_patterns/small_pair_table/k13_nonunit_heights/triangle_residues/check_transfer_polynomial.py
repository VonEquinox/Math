from collections import Counter
from pathlib import Path
from itertools import combinations
p=Path(__file__).resolve().parent;H=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];old=[sum(sum(r[i]for i in T)==1 for r in H)-13 for T in combinations(range(7),3)];assert Counter(old)=={0:17,1:17,2:1}
for h,r,n in [(6,0,154),(7,0,3196),(8,0,20944),(6,1,26673),(7,1,278120),(8,1,1070524),(6,2,1589568)]:
 d=2*(h-5)+r;f={(0,0):1}
 for v in old:
  g=Counter()
  for(i,j),z in f.items():
   for a in range(min(v,d-i)+1):g[i+a,j]+=z
   for b in range(1,r-j+1):g[i,j+b]+=z
  f=g
 assert f[d,r]==n;print('PASS native triple profile coefficient degrees',d,r,'=',n)

# Mark the exact number of increased sites independently of root enumeration.
r=3;h=6;d=2*(h-5)+r
f={(0,0,0):1}
for v in old:
 g=Counter()
 for(i,j,k),mass in f.items():
  for a in range(min(v,d-i)+1):g[i+a,j,k]+=mass
  for b in range(1,r-j+1):g[i,j+b,k+1]+=mass
 f=g
assert f[d,r,1]==278120 and f[d,r,2]==8086560
print('PASS native h6,L3 with exactly 1,2,3 increased sites:',*[f[d,r,k]for k in (1,2,3)])
