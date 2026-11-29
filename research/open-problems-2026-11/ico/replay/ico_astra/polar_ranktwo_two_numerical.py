"""Exact multi-marked capacity, not mere support. On each original column j, Y=sum marked and S-Y are both in Γ0 (the outside individual labels need NOT be balanced). A marked saturation at row i exists in the Γ0-ray relaxation only if some exact basic full representation of S_j uses only allowed marked atoms wherever the atom is positive at i. Boolean zeta transform computes every allowed-ray subset threshold. For two separate trees union their available atoms BEFORE charging outside deficits."""
from polar_ranktwo_three_forest import pre,ref,calc,prlist,components,h,S,O,reps,maxim
from functools import lru_cache
from collections import Counter
from functools import reduce
from operator import or_
from itertools import product
import numpy as np,json,sys,os

def main(outside):
 X=json.loads((h/'polar_balanced_basic_fills.json').read_text());ms=X['row_masks'];C=[];ll=[]
 for j,v in enumerate(X['columns']):
  u=v['rays'];n=len(u);ll.append(u);tot=1<<n;ar=np.zeros(tot,dtype=np.uint32);aidx={t:i for i,t in enumerate(u)}
  for f in v['fills']:
   bs=[x[0]for x in f];
   for i in range(30):
    if S[i][j]==O:continue
    x=sum(1<<aidx[t]for t in bs if ms[t]>>i&1);assert x;ar[x]|=np.uint32(1<<i)
  for i in range(n):a=ar.reshape((-1,2,1<<i));a[:,1,:]|=a[:,0,:]
  assert ar[0]==0 and int(ar[-1])==sum(1<<i for i in range(30)if S[i][j]!=O);C.append(ar)
 _,_,rows,V=pre([]);assert rows==ms;pt=ref(list(zip(*V)))[0];B=[V[i]for i in pt]
 @lru_cache(None)
 def loc(r,j):return sum(1<<a for a,t in enumerate(ll[j])if not(ms[t]&~r))
 for D,mult in reps(2):
  if outside>=0 and D[1]!=outside:continue
  E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in D];enc={}
  for k,(i,j)in enumerate(E):enc[i,j]=1<<k
  @lru_cache(None)
  def toE(j,mask):return sum(enc[i,j]for i in range(30)if mask>>i&1)
  @lru_cache(None)
  def re(T):return sum(toE(j,int(C[j][x]))for j,x in enumerate(T)if j not in D)
  @lru_cache(None)
  def rect(r,c):return sum(v for (i,j),v in enc.items()if r>>i&c>>j&1)
  trees={};res=[]
  for k,p in enumerate(prlist(D)):
   if not 3<=len(p)<=4 or any(sum(t>>j&1 for t in p)>2 for j in D):continue
   if len(components(D,p))!=1:continue # disjoint pair is processed separately
   ((d,q),)=components(D,p)
   if (d,q)not in trees:trees[d,q]=calc(d,k,q,B)['face_tuples']
   old={};masks=[]
   for _,y in trees[d,q]:
    T=tuple(reduce(or_,(loc(r,j)for r,c in y if c>>j&1),0)if j not in D else 0 for j in range(32));a=re(T);b=reduce(or_,(rect(r,c)for r,c in y),0);assert not(a&~b);old.setdefault(b,set()).add(a);masks.append(T)
   ab=maxim(old);aa=maxim(a for c in old for a in old[c]);sub=[]
   for b in ab:sub.append(maxim(a for c in old if not(c&~b)for a in old[c]))
   print('D',D,'profile',k,'real tree faces',len(trees[d,q]),'maximal binary/numeric',len(ab),len(aa),'largest possible marked-cell coverage',max(x.bit_count()for x in ab),'vs',max(x.bit_count()for x in aa),'strictly changed exact support face count',sum(any(a!=b for a in old[b])for b in old),'old/best new for old-index0',ab[0].bit_count(),max(r.bit_count()for r in sub[0]),'numeric frontier for it',len(sub[0]),flush=True)
   res.append({'ip':k,'s':len(p),'old':list(map(str,ab)),'new':list(map(str,aa)),'for_old':[[str(t)for t in z]for z in sub]})
  (h/('polar_ranktwo2_numeric_'+'_'.join(map(str,D))+'.json')).write_text(json.dumps({'D':D,'E':E,'profiles':res},separators=(',',':'))+'\n')
if __name__=='__main__':main(int(sys.argv[1])if len(sys.argv)>1 else -1)
