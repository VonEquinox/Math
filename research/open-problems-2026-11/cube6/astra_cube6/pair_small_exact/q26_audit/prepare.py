from pathlib import Path
from itertools import combinations,combinations_with_replacement as cw,permutations
from functools import reduce
from operator import xor
from collections import Counter
import sys
p=Path(__file__).resolve().parent;o=Path(sys.argv[1]).resolve();o.mkdir(exist_ok=True)
V=[s for s in range(1,64)if s!=3];Z=[tuple(map(int,l.split()))for l in (p/'dual-invariants.dat').read_text().splitlines()[1:]];assert sorted(z[0]for z in Z)==V;C=sorted(tuple(1-u.count(i)for i in range(7)) for u in cw(range(7),5));I={c:i for i,c in enumerate(C)};G=tuple(a+b for a in permutations(range(2))for b in permutations(range(2,7)));act=[[I[tuple(c[j]for j in g)]for c in C]for g in G];S=lambda c,s:int(sum(c[j]for j in range(7)if s>>j&1)==1);H=[S(c,3)for c in C];g=[sum(S(c,3|1<<i)-S(c,1<<i)for i in range(2,7))for c in C];A=[i for i in range(462)if H[i]];B=[i for i in range(462)if not H[i]and g[i]<0];U=[i for i in range(462)if not H[i]and not g[i]];assert (len(A),len(B),len(U))==(140,166,156)and min(g[i] for i in A)>=-5 and max(g[i]for i in A)==3 and max(g[i]for i in B)<=-2
for i in U:
 x=[z for z in Z if S(C[i],z[0])];val=(reduce(xor,[z[3]for z in x],0),tuple(sum((z[4]>>(4*j))&15 for z in x)%5 for j in range(6)),sum(z[5]for z in x)%12,sum(z[6]for z in x),sum(z[7]for z in x));assert val==(0,(0,0,0,0,0,0),0,0,0)
print('PASS exact explicit annihilators on 156 two-anchor row vectors (sufficiency not used)')
with (o/'rows.dat').open('w') as f:
 for i,c in enumerate(C):print(i,H[i],g[i],*[S(c,s)for s in V],file=f)
for h in (1,2,3):
 cand=cw(A,h);seen=set();rs=[]
 for x in cand:
  if sum(g[j]for j in x)<0 or x in seen:continue
  O={tuple(sorted(t[j]for j in x))for t in act};seen.update(O);rs.append(x)
 with(o/f'h{h}.dat').open('w')as f:
  for i,x in enumerate(rs):print(i,len(x),*x,file=f)
 print('PASS S2*S5 only quotients fixed how-many-hit-hole-multisets',h,len(rs),len(seen))
 if h==1:
  exc=[];found=set()
  for i in A:
   if g[i]<0:continue
   for y in [()]+[(j,)for j in B if g[i]+g[j]>=0]:
    x=(i,)+y
    if x in found:continue
    found|={tuple(t[j]for j in x)for t in act};exc.append(x)
  with(o/'h1expanded.dat').open('w')as f:
   for j,x in enumerate(exc):print(j,len(x),*[sum(S(C[i],s)for i in x)for s in V],file=f)
  assert len(exc)==19;print('PASS all exceptional h=1 configurations (one touching and at most one negative-score exterior row)',len(exc),len(found))
Q=[sum(1<<i for i in e)for e in combinations(range(7),2)if e!=(0,1)];T=[sum(1<<i for i in e)for e in combinations(range(7),3)]
for h in(4,5):
 total=0
 for p0 in range(1+(10-2*h)//2):
  t=10-2*h-2*p0
  for x in cw(Q,p0):
   for y in cw(T,t):
    ta=sum(s&3==3 for s in y);u=[sum(s>>i&1 for s in y)-sum(s>>i&1 for s in x)for i in range(7)]
    for a in range(1+(3*h-ta)//4):
     for w in cw(range(7),a):
      total+=1
      assert any((2*(u[i]+w.count(i))-(h if i<2 else 52-h)+p0-t+4*a)%5 for i in range(7))
 assert total=={4:64140,5:120}[h];print('PASS seven modulo-five degree equations exclude h',h,'all',total)
