"""Classify original physical source sets independently found by the complete-bundle solver into full graph automorphism orbits; require exact agreement with the rowwise tree through all 1,701 true 3D sections."""
from pathlib import Path
import struct,sys
def go(src,k,dump):
 src=Path(src);k=int(k);l=(src/'input').read_text().splitlines();_,_,n,g,*_=map(int,l[0].split());A=[tuple(map(int,r.split()))for r in l[2+n:2+n+g]];assert len(A)==g
 def canon(q):return min(tuple(sorted(p[i]for i in q))for p in A)
 a=list(struct.iter_unpack(f'<{k}i',(src/'x.key').read_bytes()));b=[tuple(map(int,l.split()))for l in Path(dump).read_text().splitlines()];assert all(len(q)==k for q in b)and len(set(b))==len(b);C={canon(q)for q in a};D={canon(q)for q in b};assert len(a)==len(C) and C==D;print(f'crossbound all {len(a)} canonical true-3D cores, from {len(b)} independent integer-bundle leafs')
if __name__=='__main__':go(*sys.argv[1:])
