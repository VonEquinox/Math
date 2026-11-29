"""Summarize only fully excluded signed rank-two chart bins."""
from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent
Y=json.loads((p/'t11_planar_charts.json').read_text())
f={1:1,2:2,3:3,4:4,6:6,8:8,9:9}
C=Counter();O=[]
for n,a,x in Y:
 a=tuple(i for i,j in a)
 if sum(f[i]for i in a)<11:
  C['joint additive capacities']+=1;continue
 if (a,n) in (((6,6),16),((6,6),18),((8,4),16),((8,3),17),((8,2,1),19)):
  C[a,n]+=1;continue
 O.append((n,a,x))
assert len(Y)==1164 and C=={'joint additive capacities':912,((6,6),16):6,((6,6),18):12,((8,4),16):12,((8,3),17):12,((8,2,1),19):12} and len(O)==198
print('only actual closed oriented branches',dict(C),'; survivors',len(O),dict(Counter((a,n)for n,a,x in O)))
(p/'t11_rank2_after_q16_198.json').write_text(json.dumps(O,separators=(',',':'))+'\n')
