from pathlib import Path
import json
from collections import Counter
P=Path(__file__).resolve().parent
X=json.loads((P/'t11_rank2_after_calibrated_3x3_90.json').read_text())
C=Counter(tuple(m)for N,m,L in X if tuple(m) in ((8,3),(9,3)))
Y=[z for z in X if tuple(z[1]) not in C]
assert len(X)==90 and C=={(8,3):12,(9,3):12} and len(Y)==66 and max(z[0]for z in Y)==21
print('PASS unrestricted-left-rank s2 two pure chart exclusions: 90 -> 66; exact positive-circuit max 21')
print('Remaining counts by chart:',dict(Counter((N,tuple(m))for N,m,L in Y)))
(P/'t11_rank2_after_pure_8plus3_66.json').write_text(json.dumps(Y,separators=(',',':'))+'\n')
