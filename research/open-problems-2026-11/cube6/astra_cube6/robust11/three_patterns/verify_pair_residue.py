"""No scipy, sympy or input from a solver: reconstruct every real hyperplane incidence on the original cube."""
import json,sys
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import combinations
from pathlib import Path
p=Path(__file__).resolve().parent;n=6
files=[p/'pair-residue11-best-native.json',*p.glob('pair-strict-cover-k*-m*.json')]
keep=[]
def cov(rows):
 return [sum(t for c,t in rows if sum(c[i]for i in range(6)if s>>i&1)==1)for s in range(64)]
for fp in files:
 r=json.loads(fp.read_text());K=r['k'];m=r['m']
 if K%60!=11 or m!=(29*K+11)//12:continue
 a=r['rows'];assert all(isinstance(x,int) and x>0 and len(c)==7 and sum(c)==2 and all(isinstance(z,int)for z in c)for c,x in a)and sum(x for c,x in a)==m
 H=cov(a);assert H==r['hits'] and H[0]==H[3]==0 and min(H[s]for s in range(64)if s not in(0,3))>=K
 keep.append((K,m,fp.name));print('PASS explicit',fp.name,'K',K,'sheets',m,'hist',dict(sorted(Counter(H).items())))
exec((p/'check_pair_all_dim.py').read_text().split('n=6;L=4;r=[]')[-1].replace('for s in range(1,L+1):','L=4;r=[];C=comb\nfrom itertools import product\nfor s in range(1,L+1):'))
assert keep;K,m,fn=min(keep);print('PASS all k=',K,'+60t have strict and free two-label punctured integer optimum',m,'+145t. No threshold smaller than this is inferred.')
