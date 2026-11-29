"""Canonize (6,7,18) normal multisets under all 7! permutations. Reversible, exact; row order and point relabeling only."""
import sys
from pathlib import Path
from itertools import permutations,product
from collections import Counter,defaultdict
def canon(A):
 color=defaultdict(list)
 for i in range(7):
  key=(tuple(sorted((r[0],r[1+i],tuple(sorted(r[1:])))for r in A)),);color[key].append(i)
 cs=[color[k]for k in sorted(color)];cand=[]
 for t in product(*(permutations(c)for c in cs)):
  p=sum(t,());cand.append(tuple(sorted((r[0],)+tuple(r[i+1]for i in p)for r in A)))
 return min(cand)
def main(f,o):
 C={}
 for l in Path(f).read_text().splitlines():
  v=tuple(map(int,l.split()));A=tuple(v[i:i+8]for i in range(0,len(v),8));assert len(A)==18;key=canon(A);C.setdefault(key,0);C[key]+=1
 print('six opt classes',len(C),'labelled',sum(C.values()),'multiplicities',sorted(C.values()),flush=True)
 Path(o).write_text('\n'.join(' '.join(' '.join(map(str,r))for r in k)for k in C)+'\n')
if __name__=='__main__':main(*sys.argv[1:])
