from pathlib import Path
import sys
C=int(sys.argv[2],16) if len(sys.argv)>2 else 0x82c
seen={}
for l in Path(sys.argv[1]).read_text().splitlines():
 i,m,e,k,*u=map(int,l.split())
 assert e==6 and len(u)==6+k
 B=u[:6]
 if any((b&C).bit_count()%2 for b in B):continue
 assert i not in seen;seen[i]=m
 print(l)
assert len(seen)==159 and sum(seen.values())==5190
