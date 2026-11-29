"""Independent first-cut provider reconstruction and end-to-end integer replay for six- or seven-cut hypotheses.
For each endpoint T of the first-fold cut the affine split has one variable u. Every physical 0/1 incidence
is constant or singles out u in {-1,0,1}. Include an additional generic u=5 for all nonmaximal fibres.
Only previously proved empty-fold / inherited cycle exclusions are used before the direct genuine-conflict filter.
All other providers, including any outside the selected subset, remain free for the final capacity price.
"""
from itertools import combinations,permutations
from pathlib import Path
import sys,json
from functools import lru_cache
from seven19_grid_twofold_checker import blocks,maskclass,X,CUT,E,cube,check
from seven19_direct_fold_conflict import reject
def get(g):
 G=[q for k,q in enumerate(E)if g>>k&1];p=len(G);old=[CUT[e]for e in G];di=[cube^q for q in old];masks=[maskclass(d)for d in di];R=set();F=set(di)
 F.update(x&y for x,y in combinations(di,2))
 for d,ma in zip(di,masks):
  pairs=list(combinations([v[0]for v in blocks(d)],2));ed={ij for ij in pairs if d&CUT[ij] in [v&d for v in old]}
  for a,b in pairs:
   if (a,b)in ed or any(tuple(sorted((a,t)))in ed and tuple(sorted((b,t)))in ed for t in range(8)if t not in(a,b)):F.add(d^(d&CUT[a,b]))
  V=blocks(d);anchors=[v[0]for v in V];i,j=next(v for v in V if len(v)==2)
  for x,y in combinations(anchors,2):
   for t in (-1,0,1,5):
    c=[0]*8;c[x]+=1;c[y]+=1;c[i]-=t;c[j]+=t
    h=sum(1<<s for s in range(1,128)if sum(c[q]for q in range(7)if s>>q&1)==1)
    R.add(h)
 R.difference_update(CUT.values());R={h for h in R if all(h&f for f in F)}
 return G,old,di,masks,R
def heads(g,extraF=(),normal=False):
 G,B,ds,mas,cols=get(g);cols={h for h in cols if all(h&f for f in extraF)};
 if normal:
  from seven19_actual_promotion_weight import cleanhead
  cols={h for h in cols if cleanhead((h,))}
 ne=len(G);directions=[]
 for t,(d,ma)in enumerate(zip(ds,mas)):
  legal=[h for h in cols if(h&d)in ma]
  groups=[S for S in combinations(sorted(legal),8-ne)if (not normal or cleanhead(S)) and reject(G,B+list(S))is None]
  directions.append((len(groups),t,groups))
 n,j,groups=min(directions);ge=set(G);group=[];labels=list(range(8))
 for v in permutations(labels):
  if {tuple(sorted((v[i],v[j])))for i,j in G}!=ge:continue
  def tr(s):
   m=sum(1<<v[i]for i in labels if s>>i&1);return (m^255)if m>>7 else m
  group.append(tuple(tr(s)for s in range(128)))
 def canonical(S):
  best=None
  for v in group:
   img=tuple(sorted(sum(1<<v[i]for i in range(1,128)if h>>i&1)for h in S))
   if best is None or img<best:best=img
  return best
 Z={canonical(S)for S in groups};print('independent split grid',g,len(cols),'possible true responders,',n,'initial candidate groups,',len(Z),'orbit representatives',flush=True);return Z
def run(mask,certs,tmp):
 g=int(mask);P=Path(certs);T=Path(tmp);T.mkdir(exist_ok=True,parents=True);S=heads(g);G=[u for j,u in enumerate(E)if g>>j&1];B=[CUT[u]for u in G];cert={}
 for f in P.glob('*.json'):
  z=json.loads(f.read_text());assert z['g']==g;t=tuple(map(int,z['H']));assert t not in cert;cert[t]=(f,z)
 assert set(cert)==S,(len(cert),len(S),list(S-set(cert))[:1])
 for j,(H,(f,z))in enumerate(sorted(cert.items())):
  if 'why'in z:why=reject(G,B+list(H));assert why and json.dumps(why)==json.dumps(z['why'])
  else:check(f,T/'native'/str(j))
 print('PASS first source physical original-cover whole branch',g,len(S),'complete terminals',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
