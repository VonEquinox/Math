"""One-wedge-only root decomposition. It does not assume every initially nonmaximal raw plane is a wedge.
Separate establish the normal form maximal noncut or the literal 32-point wedge; at most one such wedge
has enough Lubell budget. Worlds with zero wedges are deliberately not covered by this script.
"""
from pathlib import Path
from itertools import combinations
import sys,json,shutil
from seven19_seed_price_replay import E,CUT
from seven19_promotion_tree import atlas,canon,facts,key
from seven19_actual_promotion_weight import W,cleanhead
from seven19_virtual_folds import contexts
from seven19_direct_fold_conflict import reject
from seven19_adaptive_first import system
from seven19_grid_twofold_checker import check
from seven19_harmonic_budget import minimum
from seven19_responder_matching import exact
def initial(g,A):
 G=[e for j,e in enumerate(E)if g>>j&1];C=canon(g);B=[CUT[e]for e in G];V=set()
 for h in W:
  _,why=facts(G,g,[h],A,True)
  if why or reject(contexts(G,[h]),B+[h]):continue
  V.add(C((h,)))
 return C,G,B,V
def run(mode,table,record,proof,work,D,*graphs):
 P=Path(proof);Q=Path(work);P.mkdir(exist_ok=True,parents=True);Q.mkdir(exist_ok=True,parents=True);D=int(D);A=atlas(table,set(json.loads(Path(record).read_text())['closed']))
 if mode=='solve':
  import seven19_twofold_sparse_dual as d
  H=d.high(24)-set(CUT.values());T=sorted({r for v in d.signatures().values()for r in v})
 else:assert mode=='replay'
 if not graphs:graphs=[g for n in (6,7)for g in sorted(set(A[n].values()))]
 for gg in graphs:
  g=int(gg);C,G,B,V=initial(g,A);pp=P/str(g);qq=Q/str(g);ww=qq/'price';ww.mkdir(exist_ok=True,parents=True);pp.mkdir(exist_ok=True,parents=True);print('WEDGE starts',g,len(V),flush=True)
  undecided=0
  for m in range(1,D+1):
   U=set();ct=[0]*5
   for S in sorted(V):
    k=key(S);d0=pp/(k+'.json');F,why=facts(G,g,S,A,True);M=list(S);core=contexts(G,M)
    if why or reject(core,B+M):ct[0]+=1;continue
    h=minimum(S);n,S0=exact(G,M,F,h,cold=(mode=='replay'))
    if n>min(19-len(B)-len(S),len(S0)):ct[0]+=1;continue
    zz=ww/k
    if mode=='solve'and not d0.is_file()and not(zz/'open').is_file():
     if d.once(g,M,zz,H,T,F,h,True,True):shutil.copyfile(zz/'cert',d0)
     else:(zz/'open').touch()
    if d0.is_file():
     o=json.loads(d0.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
     if mode=='replay':check(d0,qq/'native'/k,F,h)
     ct[1]+=1;continue
    Y=system(g,S,'grid',F,h,True)
    if mode=='replay':assert Y==system(g,S,'arrangement',F,h,True)
    if Y and not Y[0]:ct[0]+=1;continue
    if not Y or m==D:ct[2]+=1;continue
    r=[S+(v,)for v in Y[3]if cleanhead(S+(v,))]
    ct[3]+=len(r);U.update(map(C,r))
   undecided+=ct[2];ct[4]=len(U);print('WEDGE',mode,g,m,len(V),ct,flush=True);V=U
   if not V:break
  print('WEDGE FAMILY',g,undecided,'unresolved',flush=True)
  if mode=='replay':assert not undecided
if __name__=='__main__':run(*sys.argv[1:])
