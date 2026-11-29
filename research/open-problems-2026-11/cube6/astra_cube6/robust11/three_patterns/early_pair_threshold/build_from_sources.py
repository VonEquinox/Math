"""Free small-k supplement packed by physical coefficient arrays; use verify_early.py instead for standalone replay without the larger working tree."""
from pathlib import Path
from collections import Counter
import json
d=Path(__file__).resolve().parent;p=d.parent;e=p.parents[1]/'pair_small_exact';base=json.loads((p/'spectrum_release/certificates.json').read_text());strict=json.loads((p/'strict_spectrum_release/certificates.json').read_text());F=lambda k: (29*k+11)//12+int(k%60 in(7,12,19,24,31,36,43,48));out={}
def add(k,R):
 if len(R)!=F(k) or str(k)in out:return
 out[str(k)]=[[dn,c,u]for (dn,c),u in sorted(Counter((dn,tuple(c))for dn,c in R).items())]
for B in [strict,base]:
 for b in B['blocks']:
  if b['k']<28:add(b['k'],[(1,c)for c,m in b['hyperplanes']for i in range(m)])
for f in sorted((p/'positive_real_spectrum').glob('*.json'))+list((p/'positive_spectrum').glob('k27-m66.json'))+list((e/'q26_audit').glob('FREE_k26*.json')):
 z=json.loads(f.read_text());k=z['k']
 if k<28:add(k,z['planes']if 'planes'in z else [(1,c)for c in z['rows']])
(d/'native_blocks.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
