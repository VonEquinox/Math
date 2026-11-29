"""Standalone coarse-price verifier for all raw 5D templates under splitting any label. Each source has one scalar free in each of 17 rows. Enumerate 32 off-cut points, price all possible layers of a fixed five-coordinate subset sum. No LP, no 6D/7D catalogue. Shape of prices can be compressed across templates."""
from pathlib import Path
from itertools import permutations
import json,gzip,sys,numpy as np
from collections import Counter
from five17_raw_template_library import P,get0
from five17_single_lift import systems
D=P/'certificate_examples'/'five17_no_single_lift_prices.json.gz'
def run(src=None):
 L,T=systems();Z=np.array([[int(s>>i&1)for i in range(5)]for s in range(32)]);opts=[]
 for d,*a in L:
  v=Z@a[:5];opts.append(np.array([v==s for s in sorted(set(v))],dtype=int));assert np.all(sum(opts[-1])==1)
 if src:
  prices=set();ss=Path(src)
  for k,(s,o)in enumerate(T):
   z=json.load(open(ss/f'case{k:04d}.json'));assert z['st']=='NO'and z['tree'][0]=='p';w=np.zeros(32,dtype=int)
   for j,m in z['tree'][1]:w[j]=m
   w+=w[::-1].copy();g=np.gcd.reduce(w);w//=g;prices.add(tuple(map(int,w)))
  # Greedy set cover over all genuine sources; each price is one 32-vector and can certify many cases.
  S=np.array([s for s,o in T]);tt=np.array(list(prices));hit=np.array([6*sum(w)>np.array([max(X@w)for X in opts])[S].sum(axis=1)for w in tt]);un=np.ones(len(T),dtype=bool);keep=[]
  while any(un):
   j=np.argmax(hit[:,un].sum(axis=1));assert any(hit[j,un]);keep.append(tt[j].tolist());un[hit[j]]=False
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump(keep,f,separators=(',',':'))
 W=np.array(json.load(gzip.open(D,'rt')),dtype=int);assert W.shape[1]==32 and W.min()>=0;S=np.array([s for s,o in T]);gap=np.array([6*sum(w)-np.array([max(X@w)for X in opts])[S].sum(axis=1)for w in W]);assert np.all(gap.max(axis=0)>0);print('PASS: marked S5 orbits',len(T),'labelled',sum(o for t,o in T),'distinct integer prices',len(W),'minimum strict integer gap',gap.max(axis=0).min(),'every real single lift of all 46,080 sources impossible',flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)
