"""Complete 15-quartic resonances for the narrow five-dimensional 2c-q band. NO only on absence of any modular resonance. Conditional exact low directions and residual native dense columns can be tested separately."""
from five7_cut_frontier import gen
from itertools import combinations,combinations_with_replacement as mr
from collections import Counter,defaultdict
import numpy as np,sys
A,C,H=gen();iH={tuple(v):j for j,v in enumerate(H)};sz=A.sum(1);X=np.array([[(-1)**((s&b).bit_count())for b in range(1,64)if b.bit_count()==4]for s in range(1,32)],dtype=np.int8);chi=np.array([(-1)**s.bit_count()for s in range(1,32)]);W=A@X;t=A@chi;pw=3**np.arange(15,dtype=np.int64);ev=np.flatnonzero(chi==1);od=np.flatnonzero(chi==-1);pos=np.flatnonzero((sz==10)&(t==10));neg=np.flatnonzero((sz==10)&(t==-10));xs=np.flatnonzero((sz==7)&(t==-5));assert(len(ev),len(od),len(pos),len(neg))==(15,16,6,16);print('exception7',len(xs),flush=True)
def sums(S,Z,n):
 T=np.array(list(mr(range(len(S)),n)),dtype=int).reshape(-1,n)if n else np.empty((1,0),dtype=int);return Z[S[T]].sum(axis=1,dtype=int),S[T]
def target(q,single7):
 # require L_I+sum low10(I) = eh_I-7 mod12; all dense 12/0. Each full ten(I)=2-4b_I.
 if single7:
  E,src=sums(ev,X,2);V=np.repeat(E,len(xs),axis=0)-np.tile(W[xs],(len(E),1)); ee=np.repeat(src,len(xs),axis=0);ll=np.tile(xs,len(E));ng=q-1
 else:
  E,src=sums(od,X,4);V=np.repeat(E,len(ev),axis=0)+np.tile(X[ev],(len(E),1));ee=np.c_[np.repeat(src,len(ev),axis=0),np.tile(ev,len(src))];ll=np.full(len(ee),-1);ng=q
 R=2*ng+7-V;ok=np.all(R%4==0,axis=1);R=R[ok]//4%3;G=defaultdict(list)
 for k,e,l in zip(R@pw,ee[ok],ll[ok]):G[int(k)].append((e,l))
 return G,ng
for q in (3,5,7):
 for single in(0,1):
  T,ng=target(q,single);nb=ng//2;na=ng-nb;D=(2-W)//4;assert np.all((2-W[np.r_[pos,neg]])%4==0);P,pc=sums(pos,D,nb);N,nc=sums(neg,D,na);K=[]
  for pr,pp in zip(P,pc):
   for k,nn in zip((N+pr)%3@pw,nc):
    if int(k)in T:K.append((pp.tolist(),nn.tolist(),T[int(k)]))
  nc=(q+9)//2;nh=17-nc-q;audit=0;hits=0;rem=[]
  for pp,nn,fam in K:
   ll=pp+nn
   for evv,j in fam:
    V0=X[evv].sum(axis=0,dtype=int)-7-W[ll].sum(axis=0,dtype=int)-(W[j]if j>=0 else 0);assert np.all(V0%12==0);v=V0//12;audit+=1
    if abs(v).sum()<=nh and (sum(v)-nh)%2==0:hits+=1;rem.append((ll,evv.tolist(),int(j),v.tolist()))
  print(q,'single7',single,'target classes',len(T),'matching labeled low placements',len(K),'expanded',audit,'fits',hits,'first',rem[:1],flush=True)
  if rem:
   import json
   from pathlib import Path
   Path('/tmp/five17q'+str(q)+'-'+str(single)+'.json').write_text(json.dumps(rem,separators=(',',':')))
