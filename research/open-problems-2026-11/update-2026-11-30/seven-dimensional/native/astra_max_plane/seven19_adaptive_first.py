"""Adaptive source enumerator for p=6,7. Initially enough genuine first-fold responders for the sparsest edge;
then choose an actually deficient known first- or second-fold in the fixed prefix. At least one further normal-form
physical noncut row pays it. A twofold response may be repeated: do not suppress candidate masks already chosen.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import shutil,json,sys
from seven19_adaptive_eight import canon,key
from seven19_first_grid_check import heads,get
from seven19_direct_fold_conflict import reject
from seven19_seed_price_replay import oracle,CUT,E,cube
from seven19_grid_twofold_checker import blocks,maskclass,maximal_sources,wedges,check
from seven19_expand_twofold import extreme
from seven19_twofold_sources import chart
from seven19_trigger_sources import gen
def system(g,S,meth,extraF=(),floor=0,virtual=False,triple=False,cycle=False,extra4=(),activity=False):
 from seven19_harmonic_budget import mass,active,active_mass
 G=[e for j,e in enumerate(E)if g>>j&1];G0=G;B=[CUT[e]for e in G]+list(S)
 ac=active(B,19-len(B))if activity else ()
 if ac:floor=max(floor,ac[0])
 if virtual:
  from seven19_virtual_folds import contexts,arrangement
  G=contexts(G,S)
 F=oracle(B,G)|set(extraF);menu={};special={}
 if cycle:
  from seven19_c6_tail import target
  special=target(G0,S)
 for e in G:
  d=cube^CUT[e];V=blocks(d);anc=[p[0]for p in V];cm={CUT[ij]&d:ij for ij in combinations(anc,2)};old=[v for h in B if (v:=h&d)in cm];k=7-len(old)
  if k>0:menu[d]=(1,e,None,d,cm,k)
  for v in old:
   f=cm[v];df=d&(cube^CUT[f]);ma=maskclass(df);k=special.get(df,7)-sum((h&df)in ma for h in B)
   if k>0:menu[df]=(2,e,f,df,ma,k)
 if triple:
  from seven19_threefold_lift_grid import budget as third_budget,grid as three_grid,arrangement as three_arr
  for df,k in third_budget(G0,B,extra4).items():menu[df]=(3,None,None,df,maskclass(df),k)
 if not menu:return ()
 answer=[]
 for dim,e,f,df,cm,k in menu.values():
  if dim==3:pool=set((three_grid if meth=='grid'else three_arr)(df))
  elif meth=='grid':pool={h for h in maximal_sources(df)if extreme(h)}
  elif dim==2:pool={h for h in chart(e,f)[0]if extreme(h)}
  else:pool={h for h in (arrangement(df) if virtual else firsts(g)) if extreme(h)}
  pool=(pool|wedges())-set(CUT.values());nxt=[h for h in pool if mass(h)>=floor and(h&df)in cm and all(h&v for v in F)and(not ac or active_mass(h,ac[1])>=ac[0])]
  answer.append((len(nxt),-k,df,sorted(nxt)))
 return min(answer,key=lambda a:a[:3])
@lru_cache(None)
def firsts(g):
 G=[e for j,e in enumerate(E)if g>>j&1];return set(gen(G)[1])
def go(mode,gg,certs,work,heads_src=None,depth=5):
 g=int(gg);z=Path(work);level=int(depth);z.mkdir(exist_ok=True,parents=True);p=z/'pricing';p.mkdir(exist_ok=True);certs=Path(certs);certs.mkdir(exist_ok=True,parents=True);G=[e for j,e in enumerate(E)if g>>j&1];assert len(G)in(6,7)
 B=[CUT[e]for e in G];can=canon(g);rounds=heads(g)
 if heads_src and heads_src!='-':
  src=Path(heads_src);S0={tuple(map(int,o['H']))for ff in src.glob('*.json')for o in[json.loads(ff.read_text())]};assert S0==rounds
 if mode=='solve':
  import seven19_twofold_sparse_dual as D
  H=D.high(24)-set(CUT.values());T=sorted({a for rr in D.signatures().values()for a in rr})
  # Reuse only self-contained exact source prices precomputed in the first layer. They are fully reverified by the replay.
  for dir in [z.parent/'six-small-br',z.parent/'seven-first-br']:
   for v in dir.glob(str(g)+'_*/cert'):
    o=json.loads(v.read_text());S=tuple(map(int,o['H']));assert o['g']==g and S in rounds;sf=certs/(key(S)+'.json')
    if not sf.is_file():shutil.copyfile(v,sf)
 bad=[];cnt={};sz=len(next(iter(rounds),()))
 for depth in range(sz,level+1):
  nx=set();cc=[0]*5
  for S in sorted(rounds):
   assert can(S)==S;k=key(S);f=certs/(k+'.json');w=reject(G,B+list(S));sf=p/k
   if w:cc[0]+=1;continue
   if mode=='solve'and not f.is_file()and not(sf/'open').is_file():
    if D.once(g,list(S),sf,H,T):assert (sf/'cert').is_file();shutil.copyfile(sf/'cert',f)
    else:(sf/'open').touch()
   if f.is_file():
    o=json.loads(f.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
    if mode=='replay':check(f,z/'native'/k)
    cc[1]+=1;continue
   C=system(g,S,'grid')
   if mode=='replay':
    A=system(g,S,'arrangement');assert A==C,(C[:3],A[:3],set(C[3])^set(A[3]))
   if C and not C[0]:cc[0]+=1;continue
   if not C or depth==level:bad.append(S);cc[2]+=1;continue
   n,kmask,d,vs=C;cc[3]+=n;nx.update(can(S+(v,))for v in vs)
  cc[4]=len(nx);cnt[depth]=cc;print('ADAPTIVE',mode,g,depth,'N',len(rounds),'direct,price,open,raw_next,orbit_next',cc,flush=True);rounds=nx
  if not rounds:break
 print('ORIGINAL all-contraction first-source tree',g,'OPEN',len(bad),'complete?',not bad,flush=True)
 if mode=='replay':assert not bad
 else:(z/'status').write_text(json.dumps(dict(g=g,bad=[list(map(str,s))for s in bad],counts=cnt)))
if __name__=='__main__':go(*sys.argv[1:])
