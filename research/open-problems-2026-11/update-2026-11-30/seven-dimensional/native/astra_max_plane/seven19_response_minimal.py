"""Minimal common responder subcover: for full doubly-responding list M, at least (3-d_e(M))_+ private single suppliers are guaranteed at fold e. A branch is automatically impossible whenever those guaranteed singles and some subset T of M pay for all 5 folds in at most s rows already rigorously excluded."""
from itertools import combinations
from pathlib import Path
from collections import Counter
from seven19_trigger_sources import gen,E
import sys
def floor(g):
 H,V=gen([e for i,e in enumerate(E)if g>>i&1]);du=[v for h,(v,a)in sorted(V.items())if sum(i>=0 for i in v)==2];masks=[sum(1<<i for i,v in enumerate(du)if v[e]>=0)for e in range(5)];out={}
 for M in range(1,1<<len(du)):
  d=[(M&w).bit_count()for w in masks];sing=[max(0,3-a)for a in d];best=15
  T=M
  while T:
   rr=[max(0,3-(T&w).bit_count())for w in masks]
   if all(a<=b for a,b in zip(rr,sing)):best=min(best,T.bit_count()+sum(rr))
   T=(T-1)&M
  out[M]=best
 return out
if __name__=='__main__':
 from seven19_response_hull import data
 g=int(sys.argv[1]);*_,rr=data(g);F=floor(g);cc=Counter();wc=Counter()
 for m,ds,igs,L,w in rr:cc[14-L,F[m]]+=1;wc[14-L,F[m]]+=w
 print('raw designated size vs min guaranteed conditional responder-cardinality (orbits,labelled)',[(p,cc[p],wc[p])for p in sorted(cc)])
