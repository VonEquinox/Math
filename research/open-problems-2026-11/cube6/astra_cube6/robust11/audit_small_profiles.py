"""Independent eligible type census: compute layer weights from each actual c, enumerate every multiset of noncut partitions."""
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement
from sys import argv
p=int(argv[1]);q=27-p
shapes=[(-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),(0,0,0,0,0,1,1)]
vs=[s for s in range(1,128)if s.bit_count()<=3]
scores=[]
for c in shapes:
 h=Counter(s.bit_count() for s in vs if sum(a for i,a in enumerate(c)if s>>i&1)==1);scores.append(tuple(h.get(i,0) for i in (1,2,3)))
pairs=Counter()
for i,x in enumerate(vs):
 for y in vs[i:]:
  if min(x.bit_count(),y.bit_count())!=1:continue
  if x.bit_count()!=1:x0,y0=y,x
  else:x0,y0=x,y
  if y0.bit_count()==1:v=1 if x0==y0 else 2
  elif y0.bit_count()==2:v=3 if x0&y0 else 6
  else:v=7 if x0&y0 else 14
  for ps in ([0]+[1<<j for j in range(7)if 1<<j not in (x,y)] if y0.bit_count()==1 else [0]):
   pairs[v,bool(ps)]+=1
want=set()
for z in combinations_with_replacement(range(6),q):
 cs=tuple(z.count(k) for k in range(6))+(p,)
 cov=[sum(co*sc[j]for co,sc in zip(cs,scores)) for j in range(3)]
 for v,sp in pairs:
  obs=v.bit_count()
  if cov[0] !=77-1-(obs==1)+sp:continue
  B=cov[1]-231+(obs==2);C=cov[2]-385+(obs==3)
  if min(B,C)<0:continue
  if obs>1 and B>=6:continue
  if obs==1 and not sp and B>=9:continue
  want.add((v,sp,B,cs))
actual=set()
for l in Path(argv[2]).read_text().splitlines():
 r=list(map(int,l.split()));_,x,y,B,n=r[:5];assert x==1 and n<=1;assert r[5+n:13+n]==[0]*8 and len(r)==20+n
 actual.add((y,bool(n),B,tuple(r[-7:])))
assert want==actual
print('native layer table',scores,'complete labels for mark decorations',dict(pairs),'matching signed type profiles',len(want),'all distinct type vectors',len({r[-1] for r in want}))
