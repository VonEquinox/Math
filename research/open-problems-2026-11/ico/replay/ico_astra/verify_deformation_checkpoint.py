'''One-command no-optimizer exact replay of all proper missing-full-vertex classes through a chosen cap, with annotated finite 5D consequences. The smaller cap 3 omits the ongoing degree-four work.'''
import sys,os
from pathlib import Path
from collections import Counter
from gale_partial_deformation import go as stress
from stress_classes import classes
from partial_gamma_verify import go as cert
from verify_full_vertex_space import go as fullcount
from verify_full_vertex_cover import run as oldall
from gale_full_vertex_space import prep
from refined_cnf import here
def main(k):
 # Successful positive certificates for all-active proper subsets include the all-full case (e.g. dropped antipodes), so the original orbit LP solver is not called here.
 stress();cr=classes(k);sz=Counter()
 for D,w in cr:cert(list(D),1,True,True);sz[len(D)]+=w
 print('PASS all sets of at most',k,'missing full-circuit target vertices on P: stress-active subsets by size (unlabelled checks, raw)',[(t,sum(len(d)==t for d,_ in cr),sz[t])for t in sorted(sz)],'; every possible width 11 needs at least',k+1,'nonfull vertices.',flush=True)
 f=Path('/tmp/ico_degen30_unique.list')
 if f.exists():
  rem=Counter()
  for x in f.read_text().splitlines():
   nm,N,*C=x.split();d=sum(int(c).bit_count()<3 for c in C);N=int(N)
   if N>=36 and d>=k+1:rem[N,d]+=1
  assert rem;print('five-dimensional candidate dictionaries after N≥36 lower and nonfull cut; N interval',min(n for n,d in rem),max(n for n,d in rem),'counts',dict(sorted(rem.items())),'total',sum(rem.values()),flush=True)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 3)
