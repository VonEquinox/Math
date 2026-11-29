"""An integer b-matching relaxation for shared physical first-fold responders.
Only original true-cut directions are used here (virtual zero-fold directions may be added separately).
Demand r_e counts additional full cuts needed after identifying the endpoints of e. Mark exactly r_e
providers in a hypothetical completion. Each remaining physical plane receives at most two marks.
The two-mark planes form a b-matching with vertex capacities r_e and distinct physical row capacities.
"""
from functools import lru_cache
from collections import Counter
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import maskclass,maximal_sources,wedges
from seven19_trigger_sources import gen
from seven19_expand_twofold import extreme
from seven19_harmonic_budget import mass
@lru_cache(None)
def menu(G):
 return gen(G)[1]
def exact(G,S,F=(),floor=0,cold=False):
 G=tuple(G);B=[CUT[x]for x in G]+list(S);Z=[cube^CUT[x]for x in G];C=[maskclass(d)for d in Z];r=[max(0,7-sum((h&d)in c for h in B))for d,c in zip(Z,C)]
 if not any(r):return 0,set()
 F=oracle(B,G)|set(F);W=wedges();V={}
 def scan(source):
  A={}
  for h in source:
   if (h in S or h in CUT.values()or mass(h)<floor or not all(h&f for f in F)or not(h in W or extreme(h))):continue
   v=tuple(j for j in range(len(G))if r[j]and(h&Z[j])in C[j]);assert len(v)<=2
   if v:A[h]=v
  return A
 V=scan(menu(G))
 if cold:
  S0=set().union(*(maximal_sources(d)for d,r0 in zip(Z,r)if r0))|W
  vv=scan(S0);assert vv==V
 Q=sorted(Counter(t for t in V.values()if len(t)==2).items())
 @lru_cache(None)
 def visit(k,u):
  if k==len(Q):return 0
  (i,j),m=Q[k];top=visit(k+1,u)
  for x in range(1,min(m,u[i],u[j])+1):
   y=list(u);y[i]-=x;y[j]-=x;top=max(top,x+visit(k+1,tuple(y)))
  return top
 m=visit(0,tuple(r))
 return sum(r)-m,set(V)
