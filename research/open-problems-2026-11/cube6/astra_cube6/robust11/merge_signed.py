"""Merge only completed per-instance terminal lines, and compare independent overlapping outputs when both used the same algorithm."""
from pathlib import Path
import sys
p=int(sys.argv[1]);out=sys.argv[2];files=sys.argv[3:];valid={int(l.split()[0])for l in Path(f'p{p}-soft.in').read_text().splitlines()};d={}
for f in files:
 for l in Path(f).read_text().splitlines():
  a=l.split();
  if a[:1]!=['QUERY']:continue
  i=int(a[1]);assert i in valid and a[-2:]==['SAT','0'];assert i not in d or d[i]==l;d[i]=l
Path(out).write_text(''.join(d[i]+'\n'for i in sorted(d))+'COMPLETE per-query union '+str(len(d))+' maintained out of '+str(len(valid))+'\n');print('signed union',len(d),'of',len(valid),'missing',sorted(valid-set(d)))
