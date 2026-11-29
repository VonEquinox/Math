"""Symmetrized row incidence relative to a prescribed simple cut graph: heuristics discover duals,
integer subset counts alone certify. First case: one cut, S6 x S2 orbit compression."""
import itertools,numpy as np,warnings,json,sys
from collections import defaultdict,Counter
from pathlib import Path
from math import comb
from scipy.optimize import linprog
warnings.filterwarnings('ignore');P=Path(__file__).parent
@__import__('functools').cache
def feat(w):
 # x7 fixed=0, merged pair labels 6,7. Swap endpoints sends t to 6-t in separated section.
 d=sum(w)//2;s=[0]
 for a in w[:6]:s+=[q+a for q in s]
 f=[0]*10
 for z,q in enumerate(s):
  k=z.bit_count()
  if q==d and k:f[k-1]+=1
  if q+w[6]==d:f[6+min(k,6-k)]+=1
 return tuple(f)
def get():
 V=defaultdict(list)
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]+['2\t0 0 0 0 0 1 1 2\t0\t0']:
  d,v,*_=l.split('\t');a=tuple(map(int,v.split()));d=int(d);
  if a==(0,)*6+(1,1):continue
  for i,j in {tuple(sorted(v))for v in itertools.combinations(a,2)}:
   r=list(a);r.remove(i);r.remove(j);w=tuple(r)+(i,j);V[feat(w)].append(w)
 return V
q=np.array([comb(6,i)for i in range(1,7)]+[2,12,30,20]);dem=q*np.array([6]*6+[5]*4)
if __name__=='__main__':
 V=get();lst=sorted(V);A=np.array(lst);y=linprog(-dem,A_ub=A,b_ub=np.ones(len(A)),options=dict(threads=1));print('all shapes',sum(map(len,V.values())),'classes',len(V),'LPm',-y.fun,'weights',y.x,flush=True)
 for scale in [1000,10000,1000000]:
  d=np.rint(y.x*scale).astype(int);c=A@d;M=max(c);b=16*M-d@dem;I=np.where(c>=M-b)[0];print('scale',scale,'budget',b,'cap',M,'remain',len(I),'count candidates',sum(len(V[lst[i]])for i in I));print('dom freq high',sorted(Counter(sum(t)for t in [lst[i]for i in I]).items()));print('y',d.tolist());
