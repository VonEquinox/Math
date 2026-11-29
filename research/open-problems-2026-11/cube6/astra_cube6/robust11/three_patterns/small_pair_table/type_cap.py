from pathlib import Path
from collections import Counter
from itertools import permutations,combinations
import numpy as np
from scipy.optimize import linprog
p=Path(__file__).resolve().parents[3]/'small/classes.txt';p=Path('astra_cube6/small/classes.txt')
G=default=sorted({(int((v&3).bit_count()),int((v&124).bit_count()))for v in range(1,128)if v.bit_count()<=3 and v!=3});V=[[v for v in range(1,128)if (v&3).bit_count()==a and(v&124).bit_count()==b]for a,b in G];O=set()
for line in p.read_text().splitlines():
 d,w,*c=map(int,line.split())
 for aa in sorted(set(combinations(c,2))):
  cc=c.copy()
  for v in aa:cc.remove(v)
  x=list(aa)+cc;hits=[sum(sum(x[i]for i in range(7)if v>>i&1)==d for v in orbit)for orbit in V];edge=sorted(x)==[0]*5+[1,1] and d==1
  if edge and sum(x[:2])==1:continue
  O.add((int(edge),tuple(hits)))
f=sorted(O);X=np.array([a for e,a in f]);N=np.array([len(v)for v in V]);E=np.array([e for e,a in f]);print('orbits',G,N,len(f))
for K,m in [(5,13),(6,15),(8,20),(13,32)]:
 sol=linprog(E,A_ub=-X.T,b_ub=-K*N,A_eq=[np.ones(len(X))],b_eq=[m],bounds=(0,None));print('no crossing real',K,m,'LP mincut',sol.fun,'dual',-sol.ineqlin.marginals,'intercept',sol.eqlin.marginals)
