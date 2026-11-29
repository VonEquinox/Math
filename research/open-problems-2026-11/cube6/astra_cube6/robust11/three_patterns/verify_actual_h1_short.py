from collections import Counter
from pathlib import Path
import json
p=Path(__file__).resolve().parent;o=p/'actual28';D=json.loads((o/'cover28-h0.json').read_text());R=list(map(tuple,D['rows']))
for v in [(1,-1,0,0,1,0,1),(1,1,-1,-1,0,1,1),(1,1,0,0,0,0,0)]:R.remove(v)
R.extend([(0,0,0,0,1,0,1),(1,0,0,0,0,0,1),(-1,-1,1,1,0,1,1)]);assert len(R)==28 and all(sum(v)==2 for v in R)
y=[sum(sum(c[j]for j in range(6)if x>>j&1)==1 for c in R)for x in range(64)];assert y[0]==0 and y[3]==1 and Counter(y[x]for x in range(64)if x not in(0,3))=={11:30,12:23,13:9}
(o/'cover28-h1.json').write_text(json.dumps(dict(actual_h=1,rows=R,q=3,hits=y),separators=(',',':')));print('PASS 28 true planes: actual pair hole exactly one, intact 62 histogram 11:30,12:23,13:9. Three replacements from strict double-hole construction.')
