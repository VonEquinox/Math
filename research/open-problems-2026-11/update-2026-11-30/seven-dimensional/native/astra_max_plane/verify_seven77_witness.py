"""Direct exact original-point check; no LP, catalogue, projection, or symmetry."""
from pathlib import Path
from collections import Counter
import json
def verify(path):
    e=json.loads(Path(path).read_text())
    n,k,m=e['n'],e['k'],e['m']
    assert (n,k,m)==(7,7,20)
    assert sum(h['mult']for h in e['planes'])==m
    assert all(len(h['normal'])==n and all(type(a)==int for a in h['normal'])and
               type(h['den'])==type(h['mult'])==int and h['den']!=0 and h['mult']>0
               for h in e['planes'])
    y=[sum(h['mult']for h in e['planes']if
           sum(a for i,a in enumerate(h['normal'])if s>>i&1)==h['den'])
       for s in range(1<<n)]
    assert y[0]==0 and min(y[1:])>=7
    out=dict(sorted(Counter(y[1:]).items()))
    assert out=={7:53,8:21,9:35,10:6,11:6,12:3,13:2,14:1}
    print('PASS 20 literal planes, 127 real nonzero points, verified coverage distribution',out)
if __name__=='__main__':
    verify(Path(__file__).resolve().parent/'certificate_examples/small7_k7_m20_split.json')
