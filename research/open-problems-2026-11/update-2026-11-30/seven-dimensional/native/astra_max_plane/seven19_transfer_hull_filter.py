"""Graph-envelope closure of each actual 18-sheet 6D restriction.
The frozen 103-source graph atlas need only contain some maximalization of each real feasible folded cover.
All fixed true cuts remain true under expansion, so its allowed extendable sets are a downward-closed hull.
"""
from functools import lru_cache
from itertools import combinations
import numpy as np
from seven19_graph_transfer import small
from seven19_seed_price_replay import E,CUT,cube
from seven19_virtual_folds import contexts
@lru_cache(None)
def union():
 D=small();assert len(D)==133269
 B=np.zeros(1<<21,'u4');B[D]=D
 # For each S, union of all atlas graphs T with S subset of T.
 for j in range(21):
  t=1<<j;Q=B.reshape(-1,2*t);Q[:,:t]|=Q[:,t:]
 return B
@lru_cache(None)
def menu(e):
 di=cube^CUT[e];r=[i for i in range(8)if i!=e[1]]
 A=[CUT[u]&di for u in combinations(r,2)];Y={q:1<<j for j,q in enumerate(A)}
 assert len(Y)==21
 return di,A,Y
def guard(G,S,virtual=True,cold=False):
 G=tuple(G);Z=contexts(G,S)if virtual else G;B=[CUT[e]for e in G]+list(S);U=union();F=set()
 for u in Z:
  d,A,Y=menu(u);R=[h&d for h in B];old=sum(Y[z]for z in set(R)if z in Y);allow=int(U[old])
  if cold:
   # Independent mask-based query for all occurring hits. Cache avoids repeatedly scanning baseline roots.
   assert allow==explicit(old)
  if not allow:return ('fold atlas has no extension',u,old),F
  for j,q in enumerate(A):
   if not allow>>j&1:F.add(d^q)
 return None,F
@lru_cache(None)
def explicit(old):
 D=small();Q=D[(D&old)==old];return int(np.bitwise_or.reduce(Q,initial=0))
if __name__=='__main__':
 from pathlib import Path
 import sys
 T=Path(sys.argv[1]);c=0
 for line in T.read_text().splitlines():
  g,p,n=map(int,line.split())
  if not 6<=p<=8:continue
  G=[e for j,e in enumerate(E)if g>>j&1];d,_=guard(G,[],False,True);assert not d;c+=1
 print('PASS independent labelled 103-source hull closure on all roots:',c)
