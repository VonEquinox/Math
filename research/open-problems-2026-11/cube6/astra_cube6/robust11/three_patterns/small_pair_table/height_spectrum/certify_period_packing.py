"""Independent tree generator; floating LP supplies only candidate prices/branch order. Each completed tree also gets immutable JSON integers."""
from scipy.optimize import linprog
from pathlib import Path
from collections import Counter
from math import floor
import numpy as np,json,sys
p=Path(__file__).resolve().parent;decks=json.loads((p/'period49-native-sources.json').read_text());C=[]
def words(i,k,x):
 if i==6:C.append(tuple(1-y for y in x+[k]));return
 for d in range(k+1):words(i+1,k-d,x+[d])
words(0,5,[]);W=np.array([[sum(c[i]for i in range(6)if s>>i&1)==1 for c in C]for s in range(1,64)],int);cap=np.full(63,7,int);cap[2]=20;scale=10**7;nall=0;Docs=[]
for pos,d in enumerate(decks):
 cnt=Counter(d);ix=sorted(cnt);A=W[:,ix];mm=np.array([cnt[j]for j in ix]);assert min(W[:,d].sum(1))==max(W[:,d].sum(1))==20;nodes=0
 def dfs(lo,up):
  global nodes;nodes+=1
  if lo.sum()>17 or up.sum()<17 or max(A@lo-cap)>0:return ['raw']
  if up.sum()==17:
   assert max(A@up-cap)>0;return ['raw']
  assert lo.sum()!=17
  res=linprog(-np.ones(len(ix)),A_ub=A,b_ub=cap,bounds=list(zip(lo,up)),method='highs-ds',options={'threads':1})
  y=np.maximum(0,np.rint(-scale*res.ineqlin.marginals).astype('int64')) if res.success else np.zeros(63,dtype='int64');y0=[(int(i),int(y[i]))for i in np.where(y>0)[0]]
  rc=scale-A.T@y;val=int(cap@y+np.maximum(rc,0)@up+np.minimum(rc,0)@lo);slack=val-17*scale
  if slack<0:return ['dual',y0]
  dl=lo.copy();du=up.copy()
  for j,r in enumerate(rc):
   if r>0:dl[j]=max(dl[j],up[j]-slack//r)
   if r<0:du[j]=min(du[j],lo[j]+slack//-r)
  if any(dl!=lo)or any(du!=up):return['tight',y0,dfs(dl,du)]
  free=np.flatnonzero(lo!=up);assert len(free);x=res.x if res.success else (lo+up)*.5;u=free[np.argmax(np.abs(x[free]-np.rint(x[free])))];t=max(lo[u],min(up[u]-1,int(floor(x[u]))));ub=up.copy();ub[u]=t;lb=lo.copy();lb[u]=t+1;return ['split',int(u),int(t),dfs(lo,ub),dfs(lb,up)]
 doc=dfs(np.zeros(len(ix),int),mm);Docs.append(doc);nall+=nodes;print(pos,'exact separate proof nodes',nodes,flush=True)
(p/'packing49-forest-free.json').write_text(json.dumps(Docs,separators=(',',':'))+'\n');print('TOTAL',len(decks),nall)
