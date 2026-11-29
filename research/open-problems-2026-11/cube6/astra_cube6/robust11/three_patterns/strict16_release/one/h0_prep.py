from pathlib import Path
from itertools import combinations_with_replacement as cw
p=Path(__file__).resolve().parent;V=list(range(64));C=[tuple(1-u.count(i)for i in range(7))for u in cw(range(7),5)];rows=[tuple(map(int,l.split()))for l in(p/'all57.dat').read_text().splitlines()]
def hit(c,d,s):return int(sum(c[j]for j in range(7)if s>>j&1)==d)
def gamma(c,d):return sum(hit(c,d,3|1<<i)-hit(c,d,1<<i)for i in range(2,7))
assert len(rows)==57 and set(r[0] for r in rows)=={12,14,15,16,18,20}
out=[];N=0
for i,(L,d,*c)in enumerate(rows):
 if hit(c,d,3)or gamma(c,d)<0:continue
 n=gamma(c,d);assert n in(0,2);N+=1
 for j,v in [(-1,None)]+([(j,z)for j,z in enumerate(C)if not hit(z,1,3)and gamma(z,1)==-2]if n==2 else[]):
  ta=n if j<0 else 0;out.append([i+1,j,L,ta,*[hit(c,d,s)+(hit(v,1,s)if v is not None else 0)for s in V]])
assert (N,len(out))==(12,112)
with(p/'h0-fixed.input').open('w')as f:
 for a in out:print(*a,file=f)
print('h0 nonunit orbit representatives',N,'actual zero-or-one outer γ-negative rows in fixed representatives',len(out))
