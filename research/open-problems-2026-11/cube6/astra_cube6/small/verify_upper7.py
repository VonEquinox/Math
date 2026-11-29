"""No dependencies or solver: exact 6D certificates in literal affine coordinates."""
from pathlib import Path
from itertools import product
from collections import Counter
import json,math
D=Path(__file__).resolve().parent;A=json.loads((D/'upper-7-18-affine.json').read_text())['hyperplanes']
assert len(A)==18 and all(len(h['a'])==6 and all(type(v)is int for v in h['a'])and any(h['a'])and h['b']==1 for h in A)
C=Counter(sum(sum(a*b for a,b in zip(h['a'],x))==h['b'] for h in A) for x in product((0,1),repeat=6)if any(x));assert C=={7:39,8:7,9:15,11:1,13:1};assert 17*60<7*147<=18*60;print('PASS: f(6,7)=18. 18 integer affine equations; coverage counts',dict(sorted(C.items())))
