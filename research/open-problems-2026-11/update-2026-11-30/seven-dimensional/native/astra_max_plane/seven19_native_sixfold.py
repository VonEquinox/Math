"""Lift five-dimensional c=6 raw templates into an unconstrained-orientation seven-dimensional putative 19-sheet cover for a fixed genuine-cut graph. Row capacity checks with all group slots integral. No result about previously discarded low columns without full pack replay."""
from five17_raw_template_library import get0
from seven19_pair_template_graphs import get,F
from seven19_high_quotient_light import Geo
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import numpy as np,sys,os,json
def build(f,x0,price):
 pp=Path(f);g=int(pp.stem[1:]);Ed=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];J=np.load(f);geo=Geo(f);u=geo.up.copy()
 for proof in json.load(open(price))['proof']:
  y=np.zeros(len(geo.D),dtype=np.int64)
  for i,h in proof:y[i]=h
  u=geo.proof(y,u);assert u is not None
 V=J['v'];r=J['req'];Z=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(np.int16);W=J['weights'];mx=(Z@W.T).max(axis=0);sl=geo.t*mx-r@W.T;hs=np.minimum(geo.t,r+np.where(W.T>0,sl//np.maximum(1,W.T),geo.t).min(axis=1));kept=[i for k,a in enumerate(geo.inds)if u[k]for i in a];kk=[k for k,a in enumerate(geo.inds)if u[k]for i in a];a=np.concatenate((Z[kept],-Z[kept],geo.F[:,kk].T),axis=1);d=np.r_[r,-hs,geo.D];
 if os.environ.get('FOLD6_NATIVE_ONLY'):
  kept=list(range(len(V)));a=Z;d=r
 V=V[kept];aut=[p for p in permutations(range(8))if {tuple(sorted((p[i],p[j])))for i,j in Ed}==set(Ed)];L,R=get0();Lid={h:i for i,h in enumerate(L)};dd=get(g);left=set(dd);outs=[]
 while left:
  pair=min(left);o={tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in pair))for p in aut};left-=o;blk,fx,ok=dd[pair]
  fixed=[j for j in range(15)if fx>>j&1];T=R[np.all(np.any(R[:,:,None]==fixed,axis=1),axis=1)];tt=np.array([z[~np.isin(z,fixed)]for z in T],dtype=int).reshape(-1,geo.t);B=np.array([[i in b for b in blk]for i in range(8)],dtype=np.int16);bb=V[:,1:]@B;de=V[:,0];z=np.gcd.reduce(np.c_[de,bb],axis=1);S=[Lid.get(tuple(v),-1)for v in np.c_[de,bb]//z[:,None]];ix=[np.flatnonzero(np.array(S)==j)for j in range(len(L))];n=len(d);U=np.array([a[ii].max(axis=0)if len(ii)else np.full(n,-620,dtype=np.int16)for ii in ix]);T2=[]
  for i in range(0,len(tt),40):
   pa=tt[i:i+40];win=np.sum(U[pa],axis=1,dtype=np.int32);valid=(win>=d).all(axis=1);T2.extend(i+k for k in np.flatnonzero(valid))
  print('g',g,'pair',pair,'orbit',len(o),'all-labelled-raw-template',len(tt),'passes-simultaneous-capacity',len(T2),flush=True);outs.append([pair,len(o),len(tt),len(T2)])
  if T2:np.savez_compressed(str(x0)+'-p'+'_'.join(''.join(map(str,e))for e in pair)+'.npz',a=a,d=d,v=V,labels=S,sel=tt[T2],indices=[int(k)for k in kept],g=g,fx=fx)
 Path(str(x0)+'-summary.json').write_text(json.dumps(outs,separators=(',',':')))
if __name__=='__main__':build(*sys.argv[1:4])
