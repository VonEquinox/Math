"""6D18/7 with marked full genuine C7 exactly, whose chosen contraction has precisely seven local true cuts. C6 inherited; by five-dimensional sharp chord theorem extra cut must be a diameter. Enumerate every lift of the one remaining folded diameter; ten original noncuts drawn from a shadow-preserving native library. Search/certificates for each branch."""
from six18_shadow_layers import build,P
from itertools import combinations
from pathlib import Path
from collections import Counter
import json,numpy as np,sys,time,os
from scipy.optimize import linprog
def go(folder,passes):
 folder=Path(folder);folder.mkdir(exist_ok=True,parents=True);raw,B,H=build();nat=np.array([[s>>i&1 for i in range(7)]for s in range(64)],dtype=np.int16);cy=[(i,(i+1)%7)for i in range(7)];G=np.array([(nat[:,i]^nat[:,j])for i,j in cy]);# on x5=0 (x6=0), i.e. parent ordinary integer index modulo32.
 E=list(combinations(range(6),2));cuts5=np.array([(nat[:32,i]^nat[:32,j])for i,j in E]);B=B[:,1:];rr=np.maximum(0,7-G.sum(axis=0))[1:];c,d=0,0
 for edge in ((0,3),(1,4),(2,5)):
  hit=cuts5[E.index(edge)];active=[q for q in edge if q<5];s=nat[:32,active].sum(axis=1);wl=[None]+([]if 5 in edge else [0,2])
  for b in wl:
   # noncut source constraint excludes critical 16-point outer cuts. For nonincident, levels0,2 are allowed. Generic empty extension always included but dominated by any nonempty lift of this same local row. Reflection swaps 0,2 when both endpoints not marked.
   if b is None and 5 not in edge:continue
   off=np.zeros(32,dtype=int)if b is None else (s==b);h=np.r_[hit,off][1:];R=np.maximum(0,rr-h);U=np.arange(len(raw));prices=[];rng=np.random.default_rng(725+sum(edge));tg=f'{edge[0]}{edge[1]}_{b}';start=time.monotonic()
   for it in range(passes):
    dr=R.astype(float)+rng.normal(0,[0,.15,.45,1][it%4],63);dr=np.maximum(dr,0);V=B[U];I=np.arange(len(U))if len(U)<6500 else rng.choice(len(U),350,replace=False)
    for tx in range(80):
     z=linprog(-dr,A_ub=V[I],b_ub=np.ones(len(I)),bounds=(0,1),method='highs',options={'threads':1});assert z.success;y=np.rint(z.x*1000000).astype(int);sc=V@y;ma=max(sc)
     if len(I)==len(U)or ma<=1000010:break
     top=min(56,len(U)-1);hi=np.argpartition(-sc,top)[:top];I=np.union1d(I,hi)
    sc=V@y;mx=int(sc.max());d0=int(R@y);prices.append(y.tolist())
    if d0>10*mx:U=U[:0];break
    U=U[sc>=d0-9*mx]
   print('branch',tg,'kept',len(U),'prices',len(prices),'seconds',round(time.monotonic()-start,1),flush=True);np.savez_compressed(folder/f'b{tg}.npz',raw=raw[U],req=R,ex=h,weights=np.asarray(prices),edge=edge,off=-1 if b is None else b)
if __name__=='__main__':go(sys.argv[1],int(sys.argv[2]))
