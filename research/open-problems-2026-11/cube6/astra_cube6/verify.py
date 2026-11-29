#!/usr/bin/env python3
"""Independent integer certificate checker, using ONLY original x=(0,1)^6 and hyperplanes."""
import json,itertools,sys
from fractions import Fraction
from collections import Counter
from pathlib import Path
def check(path):
 k=int(Path(path).stem.split('-')[1]); cert=json.loads(Path(path).read_text()); planes=[]
 for b,mu in cert.items():
    assert len(b)==7 and all(z in '012345' for z in b) and sum(map(int,b))==5
    assert type(mu) is int and mu>0
    planes.append((tuple(1-int(z) for z in b[:6]),mu))
 n=sum(mu for _,mu in planes);cy={}
 for x in itertools.product((0,1),repeat=6):
    cy[x]=sum(mu for c,mu in planes if sum(a*v for a,v in zip(c,x))==1)
 assert cy.pop((0,)*6)==0 and min(cy.values())>=k
 lower=(49*k+19)//20
 if Path(path).name.startswith('cert-'):assert n==lower
 else:assert n==int(Path(path).stem.split('-')[2])
 print(f'k={k}  planes={n} types={len(planes)}, counts={dict(sorted(Counter(cy.values()).items()))}, excess={[(x,v-k) for x,v in cy.items() if v>k]}')
 return cy
if __name__=='__main__':
 for p in sys.argv[1:]:check(p)
