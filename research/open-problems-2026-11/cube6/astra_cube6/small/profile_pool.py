"""Learn positive integer dual directions on complete, fixed column families;
one valid direction can screen all type censuses of the same cut graph.
A failed LP or a zero separation never rejects a case. Optionally save all
directions for a short integer-only replay against every case."""
import json,sys,time,os
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,csr_matrix
P=Path(__file__).resolve().parent;K=int(sys.argv[1]);H={7:18,8:20,10:25}[K];R=int(sys.argv[2]);start=int(sys.argv[3]) if len(sys.argv)>3 else 0
G={}
for ln in (P/f'six{K}.graphs').open():
 g,m,e,o,n,*d=map(int,ln.split());G[g]=(e,np.array(d,dtype=np.int32))
S=json.loads((P/f'sig6-{K}.json').read_text());T=[tuple(v) for v in S['types']];TX={t:j for j,t in enumerate(T)}
Pfs={int(e):np.array(z,dtype=np.int32) for e,z in S['options'].items() if z}
a=np.fromfile(P/'nonedge.bin','<u8');V=[x for x in range(1,128) if x.bit_count()<=3]
allA=np.stack([(a>>j)&1 for j in range(63)],axis=1).astype(np.int8)
C=np.stack([np.sum(allA[:,[r for r,v in enumerate(V) if v.bit_count()==l]],axis=1) for l in (1,2,3)],axis=1)
CT=np.array([TX.get(tuple(v),-1) for v in C],dtype=np.int16)
J={}
for ln in (P/f'boxes{K}.ids').open():
 g,n,z,*s=map(int,ln.split());J[g]=np.array(s,dtype=np.int32);assert len(s)==z
out=P/f'pool{K}-{R}';out.mkdir(exist_ok=True)
def solve(g,remain):
 e,dem=G[g];q=Pfs[e];I=np.load(P/f'six{K}-col1/g{g}.npy').astype(int)
 I=I[CT[I]>=0];order=np.argsort(CT[I],kind='stable');I=I[order];types=CT[I];gr,ix=np.unique(types,return_index=True);ids={int(t):I[a:b] for t,a,b in zip(gr,ix,[*ix[1:],len(I)])};AR=allA[I].astype(np.int32);outweights=[]
 a0=dem>0;rv=dem[a0];orig=len(remain);done=set();best=None
 for rnd in range(R):
  if not len(remain):break
  # Sample multiple profiles; prioritize profiles not already tested and
  # having extreme total rarity of their forced types.
  use=[int(z) for z in remain if z not in done]
  if not use:break
  if rnd%3==0:
   counts=np.array([len(ids.get(i,())) for i in range(len(T))]);weighted=q[use]@(1/(counts+1));oid=use[int(np.argmax(weighted))]
  elif rnd%3==1 and best is not None:oid=use[int(np.argmin(q[use]@best))]
  else:oid=use[len(use)//2]
  done.add(oid);jj=np.where(q[oid]>0)[0];ct=q[oid,jj];nc=len(jj);nf=int(a0.sum())
  Jj=[ids[int(t)] for t in jj];blocks=[allA[js][:,a0] for js in Jj];cuts=[np.unique(np.linspace(0,len(b)-1,min(len(b),13),dtype=int)) for b in blocks]
  y=None
  for it in range(15):
   nrow=sum(len(b) for b in cuts);M=np.zeros((nrow,nf+nc),np.int8);k=0
   for j,b in enumerate(cuts):M[k:k+len(b),:nf]=blocks[j][b];M[k:k+len(b),nf+j]=-1;k+=len(b)
   res=linprog(np.r_[-rv,ct],A_ub=M,b_ub=np.zeros(nrow),bounds=[(0,1)]*nf+[(0,None)]*nc,method='highs')
   if res.x is None:break
   y=res.x[:nf];z=res.x[nf:];added=False
   for j,BB in enumerate(blocks):
    scr=BB@y;bad=np.where(scr>z[j]+1e-6)[0]
    if len(bad):cuts[j]=np.unique(np.r_[cuts[j],bad[np.argsort(-scr[bad])[:min(20,len(bad))]]]);added=True
   if not added:break
  if y is None:continue
  full=np.zeros(63,dtype=np.int32);full[a0]=np.maximum(0,np.rint(y*10000)).astype(np.int32)
  assert full.min()>=0 and full.max()<=10010 and (63*10010*H)<2**31
  w=AR@full;wm=np.zeros(len(T),dtype=np.int32);wm[gr]=np.maximum.reduceat(w,ix);tar=int(dem@full);nr=remain[q[remain]@wm>=tar]
  if len(nr)<len(remain):outweights.append(full.tolist());best=wm;remain=nr
 return remain,outweights
closed=lambda:{int(l.split()[0]) for l in (P/f'six{K}-feas0.log').open() if ' cert 1 ' in l}
initial=closed();order=sorted((g for g in J if g not in initial),key=lambda g:(len(J[g]),g))
for n,g in enumerate(order):
 if n<start:continue
 op=out/f'g{g}.json'
 if op.exists():continue
 if n%10==0:initial=closed()
 if g in initial:continue
 ts=time.monotonic();remain,ye=solve(g,J[g]);op.write_text(json.dumps({'initial':J[g].tolist(),'integer_duals':ye,'remaining':remain.tolist()},separators=(',',':')))
 print(g,'before',len(J[g]),'remaining',len(remain),'witnesses',len(ye),'sec',round(time.monotonic()-ts,3),flush=True)
