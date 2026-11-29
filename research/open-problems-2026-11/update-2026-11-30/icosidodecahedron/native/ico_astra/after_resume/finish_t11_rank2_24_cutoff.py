from pathlib import Path
from collections import Counter
import json
P=Path(__file__).resolve().parent
X=json.loads((P/'t11_rank2_after_pure_8plus3_66.json').read_text())
gone=Counter({(6,6):6,(8,2,1):12,(9,2,1):12,(6,4,1):12})
assert len(X)==66 and Counter(tuple(k)for n,k,w in X if tuple(k) in gone)==gone
for f in ('t11_rank2_pure_56_after_direct_gauge.json','t11_rank2_mixed821_proper_candidates.json'):
 assert json.loads((P/f).read_text())==[]
Y=[(n,k,w) for n,k,w in X if tuple(k) not in gone]
assert Counter((n,tuple(k))for n,k,w in Y)=={(19,(9,4)):12,(20,(8,4)):12}
(P/'t11_rank2_after_pure_triple_24.json').write_text(json.dumps(Y,separators=(',',':'))+'\n')
print('PASS frozen chart transcript: 66 -> 24, maximum N=20.')
