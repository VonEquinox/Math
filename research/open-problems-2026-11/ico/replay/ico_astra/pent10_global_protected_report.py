"""Deduplicate parent/child cone certificates by literal protected-native stabilizer orbit; a strict certificate for any superset certifies all of its smaller failure sets. Template misses and incomplete jobs are never included. --replay is documented separately where actual source cones are reconstructed; this aggregation is only ledger verification."""
import sys,json,gzip
from pathlib import Path
from fractions import Fraction
from itertools import combinations
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];from reflection_search import fs,G
O=h/'pent10_fivefour';R=O/'mass';g0=[g[32:]for g in G if g[0]==0]
def report(n):
 D=[tuple(map(int,l.split()))for l in(R/f'n{n}.dat').open()];IX={}
 for ix,d in enumerate(D):
  for g in g0:IX[tuple(sorted(g[i]for i in d))]=ix
 assert len(IX)==__import__('math').comb(25,n);A=set();X=set();W=set();nr=0
 for p in[O/'gamma_pentline',O/'gamma_pentsup',O/'gamma_cover',O/'gamma_protected6',O/'gamma_game',O/'numeric']:
  for f in p.glob('*.json'):
   if f.stem.startswith(('binary_','joint_')):continue
   d=tuple(map(int,f.stem.split('_')))
   if len(d)<n:continue
   try:q=Fraction(json.loads(f.read_text())['q'])
   except Exception:continue
   if q>10:A.update(IX[t]for t in combinations(d,n))
   elif len(d)==n:W.add(IX[d])
 for f in R.glob(f'result_n{n}_*of*.log'):
  for l in f.open():
   s=l.split()
   if s and s[0]=='COVER':assert int(s[3])>10*int(s[4]);X.add(int(s[1]));nr+=1
 E=A|X;print('PASS entire protected native',n,'stratum orbit census',len(D),'literal',len(IX),'excluded by per-cone/superset',len(A),'or transferred sparse integer quota',len(X),'union',len(E),'remaining',len(D)-len(E),'terminal weak LP (not necessarily feasible)',len(W-E),flush=True)
if __name__=='__main__':report(int(sys.argv[1]))
