"""Read strict rational/integer prices and case-splits without invoking any LP. Includes self-calibrated coordinate preprocessing and exact per-type max knapsacks."""
from pathlib import Path
from collections import Counter
from itertools import chain
import numpy as np,sys,json,gzip,os
def test(J,k,tree):
 O=J['options'];e,pr=J['profiles'][k];d=np.array(J['target'],dtype='int64');p=len(J['layers']);quota=np.array([z for _,z in pr],dtype='int64');short=[O[str(i)]for i,n in pr]
 if tree[0]=='p' and all(len(v)for v in short):
  w=np.zeros(len(d)+p,dtype='int64');ss=tree[1];assert len({i for i,v in ss})==len(ss)and all(0<=i<len(w)and v>=0 for i,v in ss)
  for i,v in ss:w[i]=v
  dd=np.r_[d,-d[:p]-np.array(e)[J['layers']]];assert sum(map(int,w))*max(200,int(np.abs(dd).max()))*(1+sum(map(int,quota)))<2**61
  vv=w[:len(d)].copy();vv[:p]-=w[len(d):]
  if sum(int(n)*int((np.asarray(a,dtype='int64')@vv).max())for n,a in zip(quota,short))<int(dd@w):return 1
 opts=[np.array(a,dtype='int64')for a in short]
 if any(not x.size for x in opts):assert tree==['empty'];return 1
 W=np.concatenate(opts);V=np.concatenate([np.full(len(oo),j)for j,oo in enumerate(opts)]);X=np.r_[W.T,-W[:,:p].T];D=np.r_[d,-d[:p]-np.array(e)[J['layers']]];U=quota[V];sets=[np.where(V==j)[0]for j in range(len(quota))];L=np.zeros(len(V),dtype='int64')
 if tree[0]=='p':
  # Price obtained from a different signature profile can close this one already before individual upper pruning. This makes the pooled certificates independently checkable even when this profile also has a one-coordinate obstruction.
  w=np.zeros(len(D),dtype='int64');ss=tree[1];assert len({i for i,v in ss})==len(ss)and all(0<=i<len(w)and v>=0 for i,v in ss)
  for i,v in ss:w[i]=v
  assert sum(map(int,w))*max(int(np.abs(X).max()),int(np.abs(D).max()),1)*(1+sum(map(int,quota)))<2**61
  vv=w@X
  if sum(int(n)*int(vv[ii].max())for n,ii in zip(quota,sets)) < int(D@w):return 1
 # Recompute the same three valid rounds (not the floating search engine).
 for t in range(3):
  if any(not np.any(U[ii])for ii in sets):assert tree==['coord'];return 1
  mx=np.stack([X[:,ii[U[ii]>0]].max(axis=1)for ii in sets],axis=1);gap=mx@quota-D
  if min(gap)<0:assert tree==['coord'];return 1
  old=U.copy()
  for a,v,b in zip(mx,X,gap):
   loss=a[V]-v;sel=loss>0;U[sel]=np.minimum(U[sel],b//loss[sel])
  if np.array_equal(old,U):break
 if any(U[ii].sum()<q for ii,q in zip(sets,quota)):assert tree==['coord'];return 1
 xlim=max(int(np.abs(X).max()),int(np.abs(D).max()),1)*(1+sum(map(int,quota)))
 def go(tr):
  if tr[0]=='sum':assert any(sum(U[ii])<q or sum(L[ii])>q for ii,q in zip(sets,quota));return 1
  if tr[0]=='s':
   j,a=tr[1:3];assert L[j]<=a<U[j];ll,hh=L[j],U[j];U[j]=a;u=go(tr[3]);U[j]=hh;L[j]=a+1;v=go(tr[4]);L[j]=ll;return u+v+1
  assert tr[0]=='p';w=np.zeros(len(D),dtype='int64');assert all(0<=i<len(w)and v>=0 for i,v in tr[1])and len({i for i,v in tr[1]})==len(tr[1])
  for i,v in tr[1]:w[i]=v
  # Worst dimensions and all integer sums stay far below int64. Group knapsack can combine REAL labels only more permissively than the geometry.
  Wlim=sum(map(int,w))*xlim;assert Wlim<2**61
  nz=np.flatnonzero(w);val=w[nz]@X[nz];mx=int(val@L)
  for b,ii in zip(quota,sets):
   rest=int(b-L[ii].sum());assert 0<=rest<=int((U[ii]-L[ii]).sum());sg=ii[np.argsort(-val[ii])];vv=val[sg];cap=U[sg]-L[sg]
   for price,sz in zip(vv,cap):
    h=min(rest,int(sz));mx+=h*int(price);rest-=h
    if not rest:break
  assert mx <int(D@w);return 1
 return go(tree)
def pack(J,ds,dst,skip=False):
 T={};st=Counter()
 for k in range(len(J['profiles'])):
  f=Path(ds)/f'case{k:04d}.json'
  if f.exists():
   z=json.loads(f.read_text());st[z['st']]+=1
   if z['st']=='NO':T[k]=z['tree']
 if not skip:assert len(T)==len(J['profiles'])
 with gzip.open(dst,'wt')as fd:json.dump(T,fd,separators=(',',':'))
 return st
def audit(j,t):
 from seven19_bulk_orbit_prices import get
 J=get(j);T=json.load(gzip.open(t,'rt'));n=0
 for k,tr in T.items():n+=test(J,int(k),tr)
 print('verified graph',J['graph'],'exact strata',len(T),'of',len(J['profiles']),'proof nodes',n,flush=True);return len(T)
if __name__=='__main__':
 if sys.argv[1]=='store':
  from seven19_bulk_orbit_prices import get
  print(pack(get(sys.argv[2]),*sys.argv[3:6]))
 else:audit(sys.argv[1],sys.argv[2])
