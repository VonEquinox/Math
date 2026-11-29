import json,time
from pathlib import Path
from collections import Counter
r=json.loads(Path(__file__).with_name('ico_exact.json').read_text())['S']
W=(1<<30)-1
B=[W ^ sum(1<<j for j,x in enumerate(row) if x==[0,0]) for row in r]
# Enumerate all distinct intersections of allowed row masks; then maximize rows.
R={W}
for n,b in enumerate(B):
 R|={v&b for v in R}
 print(n,len(R),flush=True)
R=[(sum(1<<i for i,b in enumerate(B) if (v&b)==v),v) for v in R if v]
R=[(a,b) for a,b in R if a]
print('total',len(R))
print('hist',Counter((a.bit_count(),b.bit_count()) for a,b in R))
Path(__file__).with_name('ico_rects.json').write_text(json.dumps(R)+'\n')
