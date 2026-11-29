#!/usr/bin/env python3
from pathlib import Path
from collections import Counter
import json
def run():
 p=Path(__file__).parent/'certificate_examples'/'seven_round_j000_k0560.json';J=json.loads(p.read_text());assert J['k']==560 and J['m']==1452
 C=Counter()
 for z in J['planes']:
  a=z['normal'];a=tuple(a)+(2-sum(a),);v=z['mult'];assert len(a)==8 and max(a)<=1 and type(v)is int and v>0 and a not in C;C[a]=v
 assert sum(C.values())==1452 and all(C[a[1:]+a[:1]]==v for a,v in C.items())
 hit=[sum(v for a,v in C.items()if sum(a[j]for j in range(7)if S>>j&1)==1)for S in range(128)]
 assert hit==[0]+[560]*127
 print(f'7D regular C8: {len(C)} distinct normals, 1452 planes, 560 exactly on every nonzero native point; matched all 8-cyclic relabelings.')
if __name__=='__main__':run()
