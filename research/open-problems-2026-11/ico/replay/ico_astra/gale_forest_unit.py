'''Mark cells that are genuinely private in the exact ordinary width-twelve zonotopal factorization of the original slack; test any eleven of those twelve simultaneously against all path quotas.'''
from check_symmetry_controls import *
from pathlib import Path
from collections import Counter
from random import Random
from itertools import combinations
import json
def derive():
 gen=[]
 for g in ((O,(0,1),U),(O,(0,-1),U)):gen.extend(g[i:]+g[:i]for i in range(3))
 h=(4,8);si={tuple(sumq(mul((s,0),g[i])for s,g in zip(sg,gen))for i in range(3)):sg for sg in product((-1,1),repeat=6)}
 S=load(False);sig=[si[tuple(div(mul(h,x),F[f][1])for x in F[f][0])]for f in fs];prods=[]
 for a,g in enumerate(gen):
  for s in(-1,1):prods.append(([div(F[f][1],h) if sg[a]==s else O for f,sg in zip(fs,sig)],[sub(plus(dot(g,p)),mul((s,0),dot(g,p)))for p in vs]))
 D=[]
 for f,r in enumerate(S):
  for j,v in enumerate(r):
   w=[mul(u[f],a[j])for u,a in prods];assert sumq(w)==v;nn=[i for i,x in enumerate(w)if x!=O]
   if len(nn)==1:D.append((f,j,nn[0]))
 return D
def go():
 D=derive();t=json.loads((Path(__file__).parent/'private_six_cycle.json').read_text());R=Random(20261128);g=[]
 for i in range(12):
  for n in (30,32):
   p=[(f,j,k-(k>i))if n==30 else (j,f,k-(k>i))for f,j,k in D if k!=i];R.shuffle(p);g.append((n,1,p))
 for n in(30,32):
  p=[(f,j,0)if n==30 else(j,f,0)for f,j in t['private_cells']];g.append((n,0,p))
 with open('/tmp/ico_forestcontrol.dat','w')as f:
  print(len(g),file=f)
  for n,r,t in g:print(n,r,len(t),*(x for q in t for x in q),file=f)
 print('true width-12 standard private owner counts',dict(sorted(Counter(k for f,j,k in D).items())),'total',len(D))
if __name__=='__main__':go()
