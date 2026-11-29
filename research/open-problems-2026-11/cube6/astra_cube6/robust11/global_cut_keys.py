"""Upper rows and marked budgets only; deleting 311-count frees the cut count, so every key represents several p at once."""
from collections import defaultdict
from pathlib import Path
import sys
p0=int(sys.argv[1]);p1=int(sys.argv[2]);dmin=int(sys.argv[3]);prefix=Path(sys.argv[4]);seen=defaultdict(list);raw={}
for p in range(p0,p1+1):
 for l in Path(f'p{p}global.in').read_text().splitlines():
  a=list(map(int,l.split()));i,x,y,B,n=a[:5];A,W,J,D,E,F,P=a[-7:]
  if y in(7,14)and B in(0,5)or y==1 and n or y==2 and n and B in(0,1,5,6):continue
  if D<dmin:continue
  k=(x,y,B,n,A,W,J,E);seen[k].append((p,i));raw[k]=a
out=prefix.open('w');marks=prefix.with_suffix('.keys').open('w')
for j,k in enumerate(sorted(seen,key=lambda a:(-len(seen[a]),a[2],a))):
 a=raw[k];a[0]=j;print(*a,file=out);print(j,k,seen[k],file=marks)
print('distinct global keys',len(seen),'labelled input-profile keys',sum(map(len,seen.values())))
