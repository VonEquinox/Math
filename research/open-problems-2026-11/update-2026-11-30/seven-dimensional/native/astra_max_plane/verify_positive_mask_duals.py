#!/usr/bin/env python3
"""Independent exact Hasse dual verifier. Standard library only; no optimizer, no floating arithmetic."""
from itertools import permutations
from math import comb,prod
from pathlib import Path
import json,sys
def sorted_vecs(n,cap,low=0):
 if not n:yield ();return
 for v in range(low,cap//n+1):
  for tail in sorted_vecs(n-1,cap-v,v):yield (v,)+tail
def run(c):
 k,D=c['k'],c['D']; assert D==2*k-1
 ex=sorted(sorted_vecs(3,D),key=lambda a:(sum(a),a))
 measures=[sorted(set(permutations(a))) for a in ex]
 table=[]
 for neg in (1,2,3):
  for left in sorted_vecs(neg,k-1):
   for right in sorted_vecs(3-neg,k-1-sum(left)):
    deriv=left+right
    row=[sum(((-1)**((sum(t[:neg])-sum(deriv[:neg]))%2))*prod(comb(x,j) for x,j in zip(t,deriv)) for t in block) for block in measures]
    if any(row):table.append(row)
 coefficients=[0]*len(ex);indices=set()
 for i,z in c['positive_dual']:
  assert i not in indices and 0<=i<len(table);indices.add(i)
  coefficients=[a+z*b for a,b in zip(coefficients,table[i])]
 assert len(ex)==c['terms'] and min(coefficients)==c['min_coefficient']>0
 print(k,D,len(ex),len(indices),min(coefficients),flush=True)
if __name__=='__main__':
 for p in sorted((Path(__file__).parent/'certificate_examples').glob('positive_obstruction3_k*.json'),key=lambda f:int(f.stem.split('k')[-1])):run(json.loads(p.read_text()))
