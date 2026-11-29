"""Rebuild and exactly score the marked six-sign 5-D catalogue in the frozen graph-six case."""
from fractions import Fraction as F
from itertools import permutations
from functools import cache
from pathlib import Path
import sys
@cache
def direction(m):
 A=[[F(x>>j&1)for j in range(5)]+[F(1)]for x in range(1,32)if m>>(x-1)&1];k=0
 for i in range(5):
  t=next((t for t in range(k,len(A))if A[t][i]),None)
  if t is None:continue
  A[k],A[t]=A[t],A[k];A[k]=[a/A[k][i]for a in A[k]]
  for j,r in enumerate(A):
   if j!=k and r[i]:A[j]=[a-r[i]*z for a,z in zip(r,A[k])]
  k+=1
 assert all(not any(r)for r in A[k:])
 if k!=5:
  assert k==4 and m==139
  return [1,1,1,1,99,99]
 x=[a[-1] for a in A[:5]];return x+[2-sum(x)]
H=set()
for ln in open(sys.argv[1]):
 _,_,*T=map(int,ln.split());a=[direction(m)for m in T]
 for j,x in enumerate(a):
  if sorted(x)!=[-1,-1,1,1,1,1]:continue
  for p in permutations(range(6)):
   v=tuple(sorted(tuple(int(r[i])for i in p)for k,r in enumerate(a)if k!=j))
   H.add(v)
qs=sorted({u for r in H for u in r if 99 not in u});ix={u:i for i,u in enumerate(qs)}
assert len(qs)==126 and len(H)==900
out=Path(sys.argv[2])
(out/'r56dirs.txt').write_text(''.join(' '.join(map(str,d))+'\n'for d in qs));z=(out/'r56raw.txt').open('w')
for v in sorted(H):
 for a in (0,1) if any(99 in u for u in v) else (0,):
  ids=[];raw=[]
  for u in v:
   ids.append(ix.get(u,len(qs)));raw.append(sum(((x if x!=99 else a)&1)<<k for k,x in enumerate(u)))
  z.write(' '.join(map(str,ids+raw))+'\n')
