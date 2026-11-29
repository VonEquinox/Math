#!/usr/bin/env python3
"""Rebuild the positive-corner polynomial from compact symmetric Catalan R, inspect every coefficient block and all 16 formal sign branches. Standard library, exact integers."""
from itertools import product,permutations
from collections import defaultdict
from math import comb,lcm
from pathlib import Path
import json,sys
def order(t,n=4):
 if n==1:yield (t,);return
 for i in range(t+1):
  for j in order(t-i,n-1):yield (i,)+j
def run(path):
 d=json.loads(path.read_text());k=d['k'];L=k-1
 dense=[a for t in range(k)for a in order(t)]
 R={}; cat=[comb(2*i,i)//(1+i) for i in range(k)]
 for a,x in d['catalan_R']:
  for s in permutations(a):R[s]=x
 assert R[(0,0,0,0)]==d['normalization']!=0
 Q=defaultdict(int)
 for a,x in R.items():
  for mask in range(16):
   b=tuple(v+((mask>>i)&1)for i,v in enumerate(a));Q[b]+=(-1)**mask.bit_count()*x
 assert all(sum(a)<=L-2 for a,x in Q.items()if x)
 den=lcm(*cat[:L]);P={a:x*(den//cat[L-sum(a)-1]) for a,x in Q.items() if x}
 co=[1]+[-2*cat[i-1]for i in range(1,k)]
 def multiply_sqrt(f,i):
  g=defaultdict(int)
  for a,x in f.items():
   for j in range(k-sum(a)):
    b=list(a);b[i]+=j;g[tuple(b)]+=x*co[j]
  return {a:x for a,x in g.items()if x}
 layers={0:P}
 for mask in range(1,16):
  i=(mask&-mask).bit_length()-1;layers[mask]=multiply_sqrt(layers[mask^(1<<i)],i)
 coeff={s:layers[15^s] for s in range(16)};maxdeg=max(s.bit_count()+2*sum(a)for s,v in coeff.items()for a in v)
 assert maxdeg==d['D']
 # Substitute u_i=eps_i*sqrt(1-4y_i) separately in every coefficient block.
 traces=[]
 for s,F in coeff.items():
  J=F
  for i in reversed(range(4)):
   if s>>i&1:J=multiply_sqrt(J,i)
  traces.append(J)
 zero=(0,0,0,0)
 for eps in range(16):
  J=defaultdict(int)
  for s,T in enumerate(traces):
   sign=(-1)**((s&eps).bit_count())
   for a,x in T.items():J[a]+=sign*x
  if eps==0:assert J[zero];white=J[zero]
  else:assert not any(J.values())
 print('PASS k',k,'ordinary total degree',maxdeg,'nonzero corner value',white,'other branches',15,'coefficients per full jet',len(dense),'nonzero normal-form coefficients',sum(map(len,coeff.values())),flush=True)
if __name__=='__main__':
 for f in sorted((Path(__file__).parent/'certificate_examples').glob('catalan_four_k*.json')):run(f)
