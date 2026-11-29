"""Actual ten-slot supports of the short circuits M=7.  No optional
positivity; when a true balanced endpoint has a zero, every constituent
has that zero.  Nonzero residual sources are checked by exact rank."""
from t10_rank3_m7_raw import *
from itertools import product
from collections import defaultdict
Q=json.loads((P/'t10_rank3_m7_raw_survivors.json').read_text())
@lru_cache(None)
def setparts(n):
 if not n:return ((),)
 return tuple(q for p in setparts(n-1) for q in ((*p,(n-1,)),*(tuple((g+(n-1,)if j==k else g)for j,g in enumerate(p))for k in range(len(p)))))
def mask(ids):return sum(1<<i for i in set(ids))
def possible(R,D):return rk(R,ALL)>rk(R,D)
T=Counter();F=Counter();out=[]
for ix,(w,E,X,Y,b,J,Z0,Z) in enumerate(Q):
 ag,pg,gr,ax=Z0;K=[v for v in X if v!=b and v not in J]
 fail=mask(Y);M=ALL^fail
 r={v:RALL^Z[v] for v in X};d={v:M|mask(j for j in Y if v in E[j])for v in X}
 ax0=[];sz0=[];sg0=[];SS=[];dd0=[];pair_ax={}
 for gi,g in enumerate(ag):
  c=[RALL,M]
  for j in g: c[0]&=r[J[j]];c[1]|=d[J[j]];pair_ax[J[j]]=gi
  ax0.extend([gi]*(len(g)+1));sg0.extend([1]+[0]*len(g));sz0.append(len(g)+1);dd0.append(c[1])
  SS.extend([c[0],*(r[J[j]]for j in g)])
 for Zp in setparts(10-len(ax0)):
  ax=list(ax0)+[next(len(sz0)+k for k,g in enumerate(Zp)if i in g)for i in range(10-len(ax0))]
  sg=sg0+[1]*(10-len(ax0));sz=sz0+list(map(len,Zp));ds0=dd0+[M]*len(Zp);S0=SS+[RALL]*(10-len(ax0))
  if any(a+b>5 for a,b in combinations(sz,2)): continue
  opts=[];slot=tuple(range(10));ax_by_slot={a:tuple(i for i in slot if ax[i]==a)for a in set(ax)}
  if any(not possible(S0[i],ds0[ax[i]]) for i in slot):T[w,'pair alone']+=1;continue
  for k,v in enumerate(K):
   p0=next(j for j,g in enumerate(pg)if k in g);must=set(Z0[3][p0])
   L=[]
   for q in combinations(slot,3):
    a=frozenset(ax[i]for i in q)
    if len(a)!=3 or sum(sz[i]for i in a|must)>5:continue
    if all(possible(S0[i]&r[v],ds0[ax[i]]|d[v])for i in q):L.append((q,a))
   opts.append(L)
  if any(not l for l in opts):T[w,'no triple allowed']+=1; continue
  for Q1 in product(*opts):
   ts=tuple(z[0]for z in Q1)
   if len(set(ts))!=3:continue
   aset=[z[1]for z in Q1]
   # The selected true triple forces all copies of its same signed source choices.
   if any(any(tuple(sorted(z))not in ts for z in product(*(tuple(j for j in ax_by_slot[ax[i]]if sg[j]==sg[i])for i in t))) for t in ts):
    T[w,'cloned actual triples']+=1;continue
   if any(aset[i]==aset[j] and any(sg[u]!=sg[v] for u in ts[i]for v in ts[j]if ax[u]==ax[v]) for i,j in combinations(range(3),2)):
    T[w,'same projective triple incompatible signs']+=1;continue
   Psets=[set(Z0[3][g])|set().union(*(aset[k]for k in p))for g,p in enumerate(pg)]
   if any(sum(sz[i]for i in a)>5 for a in Psets) or any(len(u&v)>1 for u,v in combinations(Psets,2)):
    T[w,'whole candidate planes incompatible']+=1;continue
   S=list(S0);D=list(ds0)
   for p in pg:
    pp=pg.index(p);cm=mask(j for j in Y if set(E[j])&set(K[k]for k in p) or len(E[j])==2 and all(v in pair_ax for v in E[j]) and len(set(pair_ax[v]for v in E[j]))==2 and set(pair_ax[v]for v in E[j])<=Psets[pp])
    for a in Psets[pp]:D[a]|=cm
    for k in p:
     for i in ts[k]:S[i]&=r[K[k]]
   if any(not possible(S[i],D[ax[i]])for i in slot):
    T[w,'simultaneous true source support/image']+=1;continue
   T[w,'stay']+=1
   F[w,tuple(map(len,pg)),tuple(sz)]+=1
   out.append((ix,ax,sg,ts,S,D))
print('all physical ten-slot short layouts',dict(T),' remaining types',dict(F),flush=True)
(P/'t10_rank3_m7_actual_slots.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
