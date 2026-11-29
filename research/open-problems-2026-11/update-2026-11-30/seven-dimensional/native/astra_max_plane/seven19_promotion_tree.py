"""Recover raw graph branches from the audited frozen atlas. Two independent grid/arrangement frontiers.
Only shrinking a raw trace into a copy of a provably excluded graph adds a forbidden mask.
The optional normal-form wedge resource assumes all noncuts normalized before choosing the first source.
"""
from pathlib import Path
from itertools import combinations,permutations,product
from functools import lru_cache
from collections import defaultdict
import json,shutil,sys
from seven19_seed_price_replay import E,CUT,cube
from seven19_adaptive_eight import canon,key
from seven19_direct_fold_conflict import reject
from seven19_grid_twofold_checker import check
from seven19_first_grid_check import heads,get
from seven19_adaptive_first import system
from seven19_trigger_sources import gen
from seven19_actual_promotion_weight import cleanhead,slots,extra_wedge
@lru_cache(None)
def orbit(g):
 ed=[u for j,u in enumerate(E)if g>>j&1];I={e:1<<j for j,e in enumerate(E)};return {sum(I[tuple(sorted((p[u],p[v])))]for u,v in ed)for p in permutations(range(8))}
def atlas(path,closed):
 q=defaultdict(dict)
 for ln in Path(path).read_text().splitlines():
  g,p,n=map(int,ln.split());assert g.bit_count()==p
  if p<6 or g in closed:continue
  for t in orbit(g):assert t not in q[p];q[p][t]=g
 return q
def facts(G,g,S,A,normal=False):
 p=len(G);q={j for j,e in enumerate(E)if not g>>j&1 and (g|1<<j)in A[p+1]};d={cube^e for j,u in enumerate(E) if j not in q for e in [CUT[u]]}
 possible=[]
 for h in S:
  k=[j for j,e in enumerate(E)if (h&CUT[e])==h]
  if any(j not in q for j in k):return d,('forbidden single promotion',k)
  if k:possible.append(k)
 for s in range(2,len(possible)+1):
  for z in combinations(possible,s):
   for a in product(*z):
    if len(set(a))!=s or (g|sum(1<<i for i in a)) not in A[p+s]:return d,('forbidden simultaneous promotions',a)
 if normal:
  b=[CUT[e]for e in G];assert cleanhead(S)
  gap,why=slots(b,S)
  if gap is None:return d,why
  d|=extra_wedge(S)
 return d,None
def go(mode,gg,t,proof,record,z0,d0,style='base'):
 g=int(gg);p=g.bit_count();assert p in (6,7);D=int(d0);pure=style in ('puremax','hullpure');virtual=style in ('joint','multi','hull');hull=style in ('hull','hullpure');normal=style in ('wedge','mass','joint','multi','puremax','hull','hullpure');matching=style in ('multi','puremax','hull','hullpure');assert style in ('wedge','base','mass','joint','multi','puremax','hull','hullpure')
 from seven19_virtual_folds import contexts
 from seven19_harmonic_budget import minimum
 from seven19_transfer_hull_filter import guard
 P=Path(proof);Z=Path(z0);W=Z/'pricing';W.mkdir(exist_ok=True,parents=True);P.mkdir(exist_ok=True,parents=True);J=json.loads(Path(record).read_text());A=atlas(t,set(J['closed']));assert sum(len(set(q.values()))for q in A.values())==J['remaining']
 gs=[e for j,e in enumerate(E)if g>>j&1];B=[CUT[e]for e in gs];G=canon(g);F,why=facts(gs,g,[],A,normal);assert why is None
 if pure:F|={cube^x for x in CUT.values()}
 Q=heads(g,F,normal)
 V0=get(g)[-1];V1=gen(gs)[1];same=lambda V:{h for h in V if all(h&b for b in F)and(not normal or cleanhead((h,)))};assert same(V0)==same(V1)
 if mode=='solve':
  import seven19_twofold_sparse_dual as d
  H=d.high(24)-set(CUT.values());T=sorted({r for v in d.signatures().values()for r in v})
 else:assert mode=='replay'
 print('PROMO start',g,len(F),len(Q),style,flush=True)
 print('PROMO replay manifest',str(t),str(record),str(proof),style,D,flush=True)
 gone=0;n0=8-p;missing=0
 for l in range(n0,D+1):
  R=set();n=[0]*5
  for S in sorted(Q):
   assert G(S)==S;M=list(S);F1,why=facts(gs,g,S,A,normal)
   if pure:F1|={cube^x for x in CUT.values()}
   if why or reject(contexts(gs,S) if virtual else gs,B+M):n[0]+=1;continue
   if hull:
    reason,ban=guard(gs,M,virtual,mode=='replay')
    if reason:n[0]+=1;continue
    F1|=ban
   floor=minimum(S) if style in ('mass','joint','multi','puremax','hull','hullpure') else 0
   if matching:
    from seven19_responder_matching import exact
    r,V=exact(gs,M,F1,floor,mode=='replay')
    if r>19-len(B)-len(M) or r>len(V):n[0]+=1;continue
   k=key(S);f=P/(k+'.json');zz=W/k
   if mode=='solve'and not f.is_file()and not(zz/'open').exists():
    if d.once(g,M,zz,H,T,F1,floor,virtual,matching,reuse=pure):shutil.copyfile(zz/'cert',f)
    else:(zz/'open').touch()
   if f.is_file():
    o=json.loads(f.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
    if mode=='replay':check(f,Z/'native'/k,F1,floor)
    n[1]+=1;continue
   Q0=system(g,S,'grid',F1,floor,virtual)
   if mode=='replay':assert Q0==system(g,S,'arrangement',F1,floor,virtual)
   if Q0 and not Q0[0]:n[0]+=1;continue
   if not Q0 or l==D:n[2]+=1;continue
   r=[S+(v,)for v in Q0[3]if not normal or cleanhead(S+(v,))]
   n[3]+=len(r);R.update(map(G,r))
  n[4]=len(R);gone+=n[1];missing+=n[2];print('PROMO',mode,g,l,len(Q),n,flush=True);Q=R
  if not Q:break
 print('PROMO FULL REAL GRAPH',g,'strict',gone,'undecided',missing,flush=True)
 if mode=='replay':assert missing==0
if __name__=='__main__':go(*sys.argv[1:])
