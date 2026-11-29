"""Validate a cover dictionary in the original 64 0/1 points, no solver/numpy or S7 assumption."""
import sys,json
from pathlib import Path
from collections import Counter
from fractions import Fraction
from math import ceil
def verify(path,excess=0):
    data=json.loads(Path(path).read_text());mult=[0]*64
    for b,m in data.items():
        assert len(b)==7 and b.isascii() and b.isdigit() and sum(map(int,b))==5 and type(m) is int and m>0
        c=[1-int(t) for t in b[:6]]
        for x in range(64):
            if sum(c[j] for j in range(6) if x>>j&1)==1:mult[x]+=m
    k=min(mult[1:]);n=sum(data.values());assert mult[0]==0
    assert n==ceil(Fraction(49*k,20))+excess
    return k,n,dict(sorted(Counter(mult[1:]).items()))
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--excess',type=int,default=0);parser.add_argument('files',nargs='+');args=parser.parse_args()
    for p in args.files:print(p,verify(p,args.excess))
