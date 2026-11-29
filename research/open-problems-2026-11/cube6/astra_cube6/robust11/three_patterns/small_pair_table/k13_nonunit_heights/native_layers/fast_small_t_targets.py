"""Universal (not chart-fixed) defect transform over F3. At each T multiset orbit of the 35 physical triples, recover exact minimum number of distinguished 311/221 atoms in each allowed congruence class. This is a necessary test, not a sufficiency claim."""
from pathlib import Path
import sys
from itertools import combinations,permutations
from collections import Counter
import numpy as np
p=Path(__file__).resolve().parent;C=list(combinations(range(7),3));G=np.array([[C.index(tuple(sorted(g[j]for j in c)))for c in C]for g in permutations(range(7))],np.int8);H=np.loadtxt(p/'ternary_parity.txt',dtype=int);pw=3**np.arange(15);dst=np.memmap(sys.argv[1],dtype='u1',mode='r');mod=3**15
def gen(T):
 # Canonical augmentation uses pointwise prefix stabilizer; full canonical leaves avoid duplicate multiset orbits.
 words=[];v=np.zeros(35,dtype='int16');mn=[255]*3;hist=Counter();pwork=0
 def rec(d,st,g):
  nonlocal pwork
  if d==0:
   pwork+=1
   # Representing the same orbit more than once is harmless; no expensive full-S7 leaf filtering.
   z=((-H@(13+v))%3)@pw;D=tuple(int(dst[i*mod+z])for i in range(3));hist[D]+=1
   for i in range(3):mn[i]=min(mn[i],D[i])
   return
  for j in range(st,35):
   a=G[g,j]
   if a.min()<j:continue
   v[j]+=1;rec(d-1,j,g[a==j]);v[j]-=1
 rec(T,0,np.arange(5040));print('mass',T,'canonical-prefix leaves',pwork,'exact min required number of 311+221 modulo 3 gives',mn,'distribution',sorted(hist.items()),flush=True)
for t in map(int,sys.argv[2:]):gen(t)
