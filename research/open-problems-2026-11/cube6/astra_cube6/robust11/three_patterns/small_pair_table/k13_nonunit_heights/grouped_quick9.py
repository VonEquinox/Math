"""Necessary multi-orbit integer LP for pure outer configurations, solve heuristic first. Any negative from floating MILP to be reproduced by exact integer DP or a rational Farkas certificate before reporting."""
from itertools import combinations_with_replacement,permutations
from collections import Counter,defaultdict
from pathlib import Path
import sys,json,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
P=Path(__file__).resolve().parent;X=P/'k13m32';J=json.loads((X/'all.json').read_text());U=[s for s in range(1,128)if s.bit_count()<=3]
C=[]
for z in combinations_with_replacement(range(7),5):
 p=tuple(1-z.count(i)for i in range(7));a=tuple(sorted(Counter(z).values(),reverse=True));H=set(s for s in U if sum(p[i]for i in range(7)if s>>i&1)==1);C.append((p,a,H))
types=((5,),(4,1),(3,2),(2,2,1))
def rows(groups):
 orbit=defaultdict(list)
 for s in U:orbit[tuple(sum(s>>j&1 for j in f)for f in groups)].append(s)
 O=list(orbit.values());A=np.asarray(sorted(set(tuple(len(H.intersection(o))for o in O)+tuple(int(v==a)for a in types) +(1,)for _,v,H in C)),int).T
 return O,A
pool={}
for i,z in enumerate(J):
 if z[7]!=9 or z[9][0]or (X/f'{i}.done').is_file():continue
 f,a,b,c,e,A,B,h,g,sp,l,ss=z
 k=tuple(tuple(j for j in range(7)if (j<2)==flag and (j in ss)==seen)for flag in (True,False)for seen in (True,False));k=tuple(v for v in k if v)
 if k not in pool:pool[k]=rows(k)
 O,Z=pool[k];low=[];cap=[]
 for o in O:
  t=o[0].bit_count();rr=sum((9 if s==3 else 13)+int(s.bit_count()==1 and s.bit_length()-1 in ss)for s in o);low.append(rr);cap.append(rr if t==1 or o==[3] else rr+(A if t==2 else B))
 mix=[a,b,c,e,32];Z2=np.vstack((Z,np.sum([Z[j]for j,o in enumerate(O)if o[0].bit_count()==2 and o!=[3]],axis=0),np.sum([Z[j]for j,o in enumerate(O)if o[0].bit_count()==3],axis=0)));L=low+mix+[260+A,455+B];W=cap+mix+[260+A,455+B]
 z=milp(np.zeros(Z.shape[1]),bounds=Bounds(0,32),integrality=np.ones(Z.shape[1]),constraints=LinearConstraint(Z2,L,W),options={'threads':1,'time_limit':2})
 print(i,z.status,'heuristic feasibility',len(O),Z.shape[1],flush=True)
