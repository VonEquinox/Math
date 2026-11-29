#!/usr/bin/env python3
'''Expand distinct native affine normals, attest full S8 invariance and the exact universal orbit lower bound.'''
import itertools,json,sys
from pathlib import Path
from collections import Counter
def check(path):
 J=json.loads(Path(path).read_text());n=7;N=8;assert J['n']==7;k=J['k'];C=Counter()
 for o in J['orbits']:
  b=o['deficit'];z=o['mult'];assert len(b)==8 and all(type(t)is int and t>=0 for t in b)and sum(b)==6 and type(z)is int and z>0
  for a in set(itertools.permutations(tuple(1-x for x in b))): C[a]+=z
 r=J['central_const'];assert type(r)is int and r>=0
 # The sole constant normalized normal is 1/4 on every augmented label; it hits exactly 4|4.
 y=[sum(v for a,v in C.items()if sum(a[i]for i in range(n)if s>>i&1)==1)+r*(s.bit_count()==4) for s in range(128)]
 assert y[0]==0 and min(y[1:])>=k
 for t in range(7):
  for a,v in C.items(): assert C[a[:t]+(a[t+1],a[t])+a[t+2:]]==v
 lower=8*sum((k+D-1)//D for D in (7,12,15))+4*(k//16)+min(k%16,4)
 assert sum(C.values())+r==J['m']==lower
 print('k',k,'full S8 optimum',lower,'native hit multiplicities',sorted(set(y[1:])))
if __name__=='__main__':
 R=Path(__file__).parent/'certificate_examples'
 for k in [12,393,404]:check(R/('seven_sym_k%d.json'%k))
