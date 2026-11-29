"""Adaptive rigorous eight-cut source tree. Positive pricing is an optional terminal at any vertex, never a reason to exclude on unsuccessful solver exit. The replay follows both arrangements and independent Cramer half-grid frontiers at each nonterminal."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import hashlib,json,sys,shutil
import seven19_expand_twofold as Q
from seven19_grid_twofold_checker import chart as bounded,check
from seven19_seed_price_replay import E,CUT
from seven19_direct_fold_conflict import reject
from seven19_harmonic_budget import minimum,mass
from seven19_transfer_hull_filter import guard
def canon(g):
 ed={v for i,v in enumerate(E)if g>>i&1};per=[]
 for p in permutations(range(8)):
  if {tuple(sorted((p[a],p[b])))for a,b in ed}==ed:
   u=[0]
   for i in range(7):u +=[v|1<<p[i]for v in u]
   per.append([min(v,255^v)for v in u])
 @lru_cache(None)
 def inds(v):return [sum(1<<mp[i]for i in range(1,128)if v>>i&1)for mp in per]
 def can(S):return min(tuple(sorted(z))for z in zip(*(inds(v)for v in S)))if S else ()
 return can
def key(S):return 'root'if not S else hashlib.sha256(json.dumps(S).encode()).hexdigest()[:24]
def go(mode,gg,folder,work,depth=4):
 g=int(gg);level=int(depth);cert=Path(folder);z=Path(work);z.mkdir(exist_ok=True,parents=True);(z/'pricing').mkdir(exist_ok=True);cert.mkdir(exist_ok=True,parents=True)
 assert mode in ('solve','replay','frontier');G=[v for i,v in enumerate(E)if g>>i&1];assert len(G)==8;B=[CUT[e]for e in G];can=canon(g);seen=set();cnt={};orig=Q.chart;Q.chart=orig if mode=='solve'else bounded
 if mode=='solve':
  import seven19_twofold_sparse_dual as D
  H=D.high(24)-set(CUT.values());types=sorted({a for rr in D.signatures().values()for a in rr})
 rounds={()};unresolved=set();replayed=0;pruned=0
 for t in range(level+1):
  nx=set();cc=[0]*5
  for S in sorted(rounds):
   assert can(S)==S;ident=key(S);f=cert/(ident+'.json');sf=z/'pricing'/ident
   low=minimum(S);w=reject(G,B+list(S)) or low>420
   if not w:w,F=guard(G,S,False,mode=='replay')
   if w:cc[0]+=1;continue
   if mode=='solve' and S and not f.is_file() and not (sf/'fractional-open').exists():
    ok=D.once(g,list(S),sf,H,types,F,low)
    if ok:shutil.copyfile(sf/('cert'if(sf/'cert').exists()else'direct'),f)
    else:(sf/'fractional-open').touch()
   if f.is_file():
    o=json.loads(f.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
    assert 'why'not in o
    if mode=='replay':
     check(f,z/'native'/ident,F,low)
    cc[1]+=1;replayed+=1;continue
   C=Q.system(g,S)
   if mode=='replay':
    Q.chart=orig;C2=Q.system(g,S);Q.chart=bounded
    assert C==C2
   if C is None or C and not C[0]:cc[0]+=1;continue
   if C==[] or t==level:unresolved.add(S);cc[2]+=1;continue
   q,e,ff,cols=C;cc[3]+=len(cols)
   for h in cols:
    if mass(h)>=low and all(h&rr for rr in F):nx.add(can(S+(h,)))
  cc[4]=len(nx);cnt[t]=cc
  print('ADAPTIVE',mode,g,'level',t,'nodes',len(rounds),'geometry, price, unresolved, labelled next, orbit next',cc,flush=True)
  rounds=nx
  if not rounds:break
 print('ADAPTIVE total',g,len(unresolved),'unsettled,',replayed,'original seven-dimensional terminal prices; has complete proof?',not unresolved,flush=True)
 if mode=='replay':assert not unresolved
 if mode=='solve':(z/'status.json').write_text(json.dumps(dict(g=g,remaining=[list(map(str,s))for s in sorted(unresolved)],counts=cnt),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
