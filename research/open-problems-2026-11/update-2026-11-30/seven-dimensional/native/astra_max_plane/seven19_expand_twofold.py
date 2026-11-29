"""For the 8-true-cut stratum (no 9-true-cut solutions), without loss every noncut row is globally maximal: any enlargement to a ninth true cut would itself be impossible. Pick in turn a still uncovered genuine 5D new-cut requirement of a true twofold, then enumerate all chart lifts. Only label canonicalization is used for duplicate states, never symmetry imposed on the system. Return an explicit frontier for further original-point or simultaneous-quota certification."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json,sys
from seven19_seed_price_replay import E,CUT,oracle
from seven19_twofold_sources import chart,CUBE
@lru_cache(None)
def extreme(h):
 B={};M=8191
 while h:
  lo=h&-h;x=lo.bit_length()-1;h^=lo;v=[x>>j&1 for j in range(7)]
  for i in range(7):
   k=v[i]
   if not k:continue
   if i not in B:
    inv=pow(k,-1,M);B[i]=[(a*inv)%M for a in v]
    if len(B)==7:return True
    break
   v=[(a-k*b)%M for a,b in zip(v,B[i])]
 return False
def system(g,S):
 gs=[v for j,v in enumerate(E)if g>>j&1];B=[CUT[e]for e in gs]+list(S);pairs={}
 try:F=oracle(B,gs)|{CUBE^v for v in CUT.values()}
 except AssertionError:return None
 for e in gs:
  di=CUBE^CUT[e];rep=[u for u in range(8)if u!=e[1]];F1={CUT[q]&di:q for q in combinations(rep,2)};R=[F1[z]for h in B if(z:=h&di)in F1];ed=set(R)
  if any((i,j)in ed and(i,k)in ed and(j,k)in ed for i,j,k in combinations(rep,3)):return None
  for f in R:
   M,df,cm=chart(e,f);q=7-sum((h&df)in cm for h in B)
   if q>0:
    assert q==1;pairs[df]=(e,f,M)
 if not pairs:return []
 res=[]
 for df,(e,f,M)in pairs.items():
  h=[v for v in M if v not in S and extreme(v)and all(v&z for z in F)];res.append((len(h),e,f,sorted(h)))
 return min(res,key=lambda a:(a[0],a[1:3]))
def run(gg,depth,dst):
 g=int(gg);depth=int(depth);p=Path(dst);p.mkdir(exist_ok=True,parents=True);G={e for j,e in enumerate(E)if g>>j&1};assert len(G)==8
 maps=[]
 for perm in permutations(range(8)):
  if {tuple(sorted((perm[i],perm[j])))for i,j in G}!=G:continue
  m=[0]
  for i in range(7):m +=[u|1<<perm[i]for u in m]
  maps.append([min(v,255^v)for v in m])
 @lru_cache(None)
 def lift(h):
  q=[j for j in range(1,128)if h>>j&1];return [sum(1<<m[j]for j in q)for m in maps]
 def can(S):return min(tuple(sorted(P)) for P in zip(*(lift(h)for h in S)))if S else tuple()
 now={()};ended=set()
 for t in range(depth):
  nx=set();kills=0;cnt=0;size=[]
  for S in sorted(now):
   C=system(g,S)
   if C==[]:ended.add(S);continue
   if not C or not C[0]:kills+=1;continue
   count,e,f,hs=C;cnt+=count;size.append(count)
   for h in hs:nx.add(can(S+(h,)))
  print(g,'depth',t,'states',len(now),'direct none',kills,'raw next',cnt,'true frontier',len(nx),'fully supplied',len(ended),'domains range',min(size,default=0),max(size,default=0),flush=True);now=nx
 for i,S in enumerate(sorted(now|ended)):(p/f'{g}_{i}.json').write_text(json.dumps(dict(g=g,H=list(map(str,S))),separators=(',',':')))
if __name__=='__main__':run(*sys.argv[1:])
