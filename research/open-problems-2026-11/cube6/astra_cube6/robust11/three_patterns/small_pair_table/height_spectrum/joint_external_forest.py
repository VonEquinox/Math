"""One finite joint price tree for all 5362 possible external masks, including arbitrary nonunit ones. Discovery only; certificate verification in verify_external_forest.py."""
from pathlib import Path
import numpy as np,json,sys,warnings
from scipy.optimize import linprog
from collections import Counter
p=Path(__file__).resolve().parent;out=p/'external_forest';out.mkdir(exist_ok=True)
if __name__=='__main__':
 warnings.filterwarnings('ignore');lines=Path(sys.argv[1]).read_text().splitlines();masks=[int(l.split()[0])for l in lines];E=np.array([[(m>>i)&1 for i in range(63)]for m in masks],dtype=np.int64);D=json.loads((p/'period49-native-sources.json').read_text());from itertools import combinations_with_replacement as cw
 C=sorted((tuple(1-v.count(j)for j in range(7))for v in cw(range(7),5)),reverse=True);W=np.array([[sum(c[j]for j in range(6)if s>>j&1)==1 for c in C]for s in range(1,64)],int);bb=np.full(63,7,int);bb[2]=14;scale=1000000
 for g,deck in enumerate(D):
  dest=out/f'{g}.json'; 
  if dest.is_file():continue
  cc=Counter(deck);ix=sorted(cc);mm=np.array([cc[i]for i in ix]);A=W[:,ix];nodes=0
  def dfs(lo,up,active):
   global nodes;nodes+=1;assert len(active)
   if lo.sum()>18 or up.sum()<18:return ['raw']
   prop=A@lo-bb
   if max(prop)>1:return ['raw']
   if up.sum()==18:
    prop=np.maximum(prop,A@up-bb)
    if max(prop)>1:return ['raw']
   kill=(prop>0); 
   if any(kill):
    nex=active[np.all(E[active][:,kill]!=0,axis=1)]
    if len(nex)<len(active):return ['rawfilter',dfs(lo,up,nex)if len(nex)else 0]
   assert lo.sum()!=18 and up.sum()!=18
   cap=bb+E[active[0]];sol=linprog(-np.ones(len(ix)),A_ub=A,b_ub=cap,bounds=list(zip(lo,up)),method='highs-ds',options={'threads':1})
   yy=np.maximum(0,np.rint(-scale*sol.ineqlin.marginals).astype('int64'))if sol.success else np.zeros(63,dtype='int64');assert max(yy)<10**10
   r=scale-A.T@yy;sl=int(bb@yy+np.maximum(r,0)@up+np.minimum(r,0)@lo-18*scale)+(E[active]@yy);y=[[int(i),int(yy[i])]for i in np.nonzero(yy)[0]]
   if min(sl)<0:
    nex=active[sl>=0];return ['price',y,dfs(lo,up,nex)if len(nex)else 0]
   d=max(sl);ll=lo.copy();uu=up.copy()
   for j,t in enumerate(r):
    if t>0:ll[j]=max(ll[j],up[j]-d//t)
    if t<0:uu[j]=min(uu[j],lo[j]+d//-t)
   if np.any(ll!=lo)or np.any(uu!=up):return ['tight',y,dfs(ll,uu,active)]
   # Isolate a hard outsider from broad set when joint cut is weak to prevent tree explosion.
   if len(active)>1:
    h=max(1,min(len(active)//2,16));return ['class',int(h),dfs(lo,up,active[:h]),dfs(lo,up,active[h:])]
   free=np.flatnonzero(lo!=up);assert len(free);x=sol.x if sol.success else (lo+up)*.5;j=free[np.argmax(np.abs(x[free]-np.rint(x[free])))];t=int(np.clip(np.floor(x[j]),lo[j],up[j]-1));ll=lo.copy();uu=up.copy();ll[j]=t+1;uu[j]=t;return ['split',int(j),t,dfs(lo,uu,active),dfs(ll,up,active)]
  doc=dfs(np.zeros(len(ix),int),mm,np.arange(len(E)));dest.write_text(json.dumps(doc,separators=(',',':')));print('COMPLETE',g,'exact joint price nodes',nodes,flush=True)
