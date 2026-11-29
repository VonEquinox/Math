"""Expand all signed-lattice survivors and all six real orientations of every 2111 B shadow. Results are true native once subtracted. No assumed symmetries or cone truncation."""
import numpy as np
from pathlib import Path
from collections import Counter
from ast import literal_eval
from itertools import product,combinations
p=Path(__file__).resolve().parent
exec((p/'pair_mitm_prepare.py').read_text().split("target=[];Qlab=[]")[0])
BB=list(combinations(range(2,7),2));cs=[]
for b,c in BB:
 T=set(range(2,7))-{b,c};l=[]
 for i in(0,1):
  for k in sorted(T):
   am=[1 if j==i or j in T and j!=k else -1 if j==k else 0 for j in range(7)];l.append((x@am[:6]==1).astype(int))
 cs.append(l)
for h in range(2,6):
 reg={a[0]:a for l in(p/f'crossless-h{h}-special-targets.txt').read_text().splitlines() if l and (a:=literal_eval(l))}
 C=Counter();seq=0;seen=set()
 with(p/f'crossless-h{h}-special-upper.in').open('w')as f:
  for line in (p/f'crossless-h{h}-special-surv.txt').read_text().splitlines():
   i,q,*vs=line.split();ii=int(i);_,typ,L,ed,a,b=reg[ii];E=[int(s)for s in vs];y=np.zeros(64,dtype=int);y[V]=11-D[:,list(L)].sum(axis=1)
   for s in E:y[s]+=1
   for dirs in product(range(6),repeat=h):
    t=y.copy()
    for k,di in zip(ed,dirs):t[V]-=cs[k][di][V]
    q=tuple(t);key=(ii,q)
    if key in seen:continue
    seen.add(key);print(seq,ii,27-h-len(L),*q,file=f);seq+=1;C[typ]+=1
 print('h',h,'labelled native targets',seq,'types',C,flush=True)
