"""Exact verification of the 20-plane construction at all 128 Boolean points."""
import json
from collections import Counter
from itertools import product
from pathlib import Path
here=Path(__file__).resolve().parent
path=here/'astra_max_plane/certificate_examples/small7_k7_m20_split.json'
planes=json.loads(path.read_text())['planes']
assert sum(r['mult'] for r in planes)==20
assert all(r['den']!=0 and type(r['mult']) is int and r['mult']>=1 for r in planes)
count=Counter()
for x in product((0,1),repeat=7):
    h=sum(r['mult'] for r in planes if sum(a*t for a,t in zip(r['normal'],x))==r['den'])
    assert h>=7 if any(x) else h==0
    count[h]+=1
assert sorted(count.items())==[(0,1),(7,53),(8,21),(9,35),(10,6),(11,6),(12,3),(13,2),(14,1)]
print('PASS: 20 planes; origin avoided; 127 points at least seven times:',dict(sorted(count.items())))
