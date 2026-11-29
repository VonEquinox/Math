"""Exact integer capacity certificates from warm LP suggestions for a fixed set of p distinct cut sheets.
Each >= assertion is strict integer, never a floating solver infeasibility. Includes repeated cuts and one nonunit.
Usage: python near_dual.py NUMBER_OF_MISSING_CUTS OUTPUT_STEM [GRAPH_START GRAPH_END]."""
import collections,itertools as it,sys,json,os
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize._highspy import _core
P=Path(__file__).resolve().parent;V=[s for s in range(1,128)if s.bit_count()<=3];ix={s:i for i,s in enumerate(V)};lev=np.array([s.bit_count()-1 for s in V]);weight=np.array([(10,2,1)[a]for a in lev]);lab=range(7);E=np.array([s for s in V if s.bit_count()==2]);zeros=np.zeros(63,dtype=np.int64);Z=[(lev==j)for j in range(3)];score=np.array([7,21,35]);cw=[(2,10,20)]
def foot(c,d):return [int(sum(c[j]for j in lab if s>>j&1)==d)for s in V]
def sm(p,s):return sum(1<<p[j]for j in lab if s>>j&1)
co=set()
for l in (P.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());co.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(co)==243
groups=[]
for d,a in sorted(co):
 f=np.array(foot(a,d),dtype=np.int64);z=np.array([f[t].sum()for t in Z]);w=int(weight@f)
 if w<37:continue
 A=np.array([foot(b,d)for b in sorted(set(it.permutations(a)))],dtype=np.int64)
 groups.append((w,d,a,z,A))
groups.sort(key=lambda a:(-a[0],a[2]))
units=[i for i,g in enumerate(groups)if g[0]==60];spec=[i for i,g in enumerate(groups)if g[0]<60]
assert len(units)==7
perms=[(p,{s:sm(p,s)for s in V})for p in it.permutations(lab)];LPcache={}
class Mod:
 def __init__(self,ids):
  self.ids=ids;k=len(ids);R=[]
  for i,j in enumerate(ids):
   c=groups[j][4];q=np.zeros((c.shape[0],k));q[:,i]=-1;R.append(np.hstack((c,q)))
  R=csr_matrix(np.vstack(R),dtype=np.float64);m=R.shape[0]
  self.h=h=_core._Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.addVars(63+k,np.r_[np.full(63,-1.),np.full(k,-63.)],np.r_[np.ones(63),np.full(k,63.)]);h.addRows(m,np.full(m,-np.inf),np.zeros(m),R.nnz,R.indptr.astype('i'),R.indices.astype('i'),R.data)
  h.changeObjectiveSense(_core.ObjSense.kMaximize);self.ii=np.arange(63+k,dtype='i');self.jj=np.arange(63,dtype='i')
 def separate(self,r,qq,allow):
  h=self.h;h.changeColsBounds(63,self.jj,-allow.astype(float),np.ones(63));h.changeColsCost(len(self.ii),self.ii,np.r_[r,-np.array(qq)]);h.run()
  if h.getObjectiveValue()<1e-7:return None
  x=np.array(h.getSolution().col_value[:63])
  for q in (10,100,1000,10000,1000000,100000000):
   y=np.rint(x*q).astype(np.int64);y[~allow]=np.maximum(0,y[~allow]);M=sum(v*(groups[t][4]@y).max()for t,v in zip(self.ids,qq));g=int(r@y-M)
   if g>0:return y,int(M)
  return None
def profile(m):
 n=6+m;ls=[]
 for sp in [-1]+spec:
  nr=n-(sp>=0)
  for cut in it.combinations(range(nr+6),6):
   u=np.diff(np.r_[-1,cut,nr+6])-1
   z=sum(q*groups[t][3]for q,t in zip(u,units))+(groups[sp][3]if sp>=0 else 0)+(21-m)*np.array(cw[0])-11*score
   if np.maximum(0,-z).sum()>2:continue
   v=[(t,int(q))for q,t in zip(u,units)if q]
   if sp>=0:v.append((sp,1))
   ls.append((list(z),v,0 if sp<0 else 60-groups[sp][0]))
 return ls
def graphreps(m):
 uns=set(it.combinations(E,m));out=[]
 while uns:
  f=min(uns);G=[]
  for p,mp in perms:
   z=tuple(sorted(mp[s]for s in f));uns.discard(z)
   if z==f:G.append(mp)
  out.append((f,G))
 return out
def patterns(G):
 ss=set(it.combinations_with_replacement(V,2));rr=[]
 while ss:
  a,b=min(ss);orbit={(min(mp[a],mp[b]),max(mp[a],mp[b]))for mp in G};ss-=orbit;rr.append((ix[a],ix[b],len(orbit)))
 assert sum(k for a,b,k in rr)==2016;return rr
def main():
 m=int(sys.argv[1]);prefix=Path(sys.argv[2]);pfs=profile(m);gs=graphreps(m);ct=collections.Counter();certs=open(str(prefix)+'-rays.jsonl','w');remaining=open(str(prefix)+'-live.tsv','w');print('m',m,'graphs',len(gs),'profiles incl extra cuts and one heavy nonunit',len(pfs),flush=True)
 for i,(f,G)in enumerate(gs):
  if len(sys.argv)>3 and not(int(sys.argv[3])<=i<=int(sys.argv[4])):continue
  rr=patterns(G);base=np.array([sum(int(s&e).bit_count()==1 for e in E if e not in f)for s in V]);goal=11-base
  for k,(z,sel,loss_w)in enumerate(pfs):
   z=np.array(z);ids,qq=zip(*sel);remain={}
   for a,b,o in rr:
    dd=np.bincount(lev[[a,b]],minlength=3)
    if np.any(dd+z<0)or loss_w>3+weight[a]+weight[b]:continue
    exact=np.isin(lev,np.flatnonzero(dd+z==0));exact[[a,b]]=True;remain[a,b]=exact
   countbefore=len(remain);ct['necessary']+=countbefore
   if ids not in LPcache:LPcache[ids]=Mod(ids)
   h=LPcache[ids];dead=0;live=[]
   while remain:
    (a,b),mask=next(iter(remain.items()));r=goal.copy();r[a]-=1;r[b]-=1;q=h.separate(r,qq,mask)
    if q is None:live.append((a,b));del remain[a,b];continue
    y,M=q;neg=y<0;z0=int(goal@y-M);bad=[(u,v)for (u,v),ad in remain.items()if not np.any(neg&~ad)and z0-y[u]-y[v]>0];assert (a,b)in bad
    certs.write(json.dumps([i,k,list(map(int,f)),sel,list(map(int,y)),[list(q)for q in bad]])+'\n')
    for jj in bad:del remain[jj]
    dead+=len(bad)
   ct['dead']+=dead;ct['lp_open']+=len(live)
   for a,b in live:remaining.write(' '.join(map(str,[i,k,V[a],V[b]]))+'\n')
   print('graph',i,'profile',k,'necessary',countbefore,'rays eliminated',dead,'still LP-open',len(live),flush=True);remaining.flush();certs.flush()
 print('TOTAL',m,dict(ct),flush=True)
if __name__=='__main__':main()
