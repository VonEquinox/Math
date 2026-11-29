"""Build exhaustive strata for least still-open graph roots after integer duals.
Exact column elimination with multiple directions at once. All-matrices complete.
Outputs only whole graph families (no symmetry imposed inside an unknown cover)."""
import sys,os
from pathlib import Path
import json,numpy as np,time
from collections import defaultdict
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
N=int(sys.argv[1]);stem=sys.argv[2]
K=7;M=18;P=Path(__file__).parent
T=list(map(tuple,json.loads((P/'sig6-7.json').read_text())['types']));tx={t:i for i,t in enumerate(T)};jopt=json.loads((P/'sig6-7.json').read_text())['options'];G={}
for l in (P/'six7.graphs').open():
 g,m,e,ord,n,*d=map(int,l.split());G[g]=(e,np.array(d,np.int32))
raw=np.fromfile(P/'nonedge.bin','<u8');A=np.stack([(raw>>i)&1 for i in range(63)],axis=1).astype(np.int8);V=[s for s in range(1,128) if s.bit_count()<=3]
sig=np.stack([np.sum(A[:,[i for i,s in enumerate(V) if s.bit_count()==j]],axis=1) for j in (1,2,3)],axis=1);ct=np.array([tx.get(tuple(v),-1) for v in sig],np.int16)
dead={int(l.split()[0]) for l in (P/'six7-feas0.log').open() if ' cert 1 ' in l}
warm={};ex={}
for l in open(P/os.environ.get('REG_WARM','warm7.ids')):
 g,n,*ss=map(int,l.split());assert len(ss)==n;warm[g]=ss
for l in (P/'warm7.ids.w').open():
 g,*y=map(int,l.split());ex.setdefault(g,[]).append(y)
for fn in sys.argv[3:]:
 for line in Path(fn).open():dead.add(int(line.split()[0]))
reg=[(len(v),g,v) for g,v in warm.items() if g not in dead];reg.sort()
fs=(P/f'{stem}.in').open('w');obs=(P/f'{stem}.roots').open('w');num=0
for _,g,oids in reg[:N]:
 e,d=G[g];Q=np.asarray(jopt[str(e)],dtype=np.int32);ids=np.load(P/f'six7-col1/g{g}.npy');ids=ids[ct[ids]>=0];types=ct[ids];seq=np.argsort(types,kind='stable');ids,types=ids[seq],types[seq];uniq,off=np.unique(types,return_index=True);lists={int(t):np.arange(i,j) for t,i,j in zip(uniq,off,[*off[1:],len(ids)])}
 ar=A[ids];wbase=[];yp=P/f'pool7-24/g{g}.json'
 if yp.exists():wbase=json.loads(yp.read_text())['integer_duals']
 allY=np.array(list({tuple(y) for y in (wbase+ex.get(g,[]))}),np.int32)
 if allY.size:assert allY.min()>=0 and int(allY.max())*63*M<2**31
 W=ar@allY.T if allY.size else np.zeros((len(ids),0),np.int32);tb=allY@d if allY.size else np.zeros(0,dtype=np.int32)
 ncase=0;secs=time.monotonic();ncols=0
 for o in oids:
  q=Q[o];tt=np.where(q>0)[0];qs=q[tt]
  if not all(t in lists for t in tt):continue
  xs=[lists[t] for t in tt]
  if W.shape[1]:
   for _ in range(5):
    hi=np.stack([W[x].max(axis=0) for x in xs]);gap=qs@hi-tb
    if (gap<0).any():xs=[];break
    nx=[x[(W[x]>=b-gap).all(axis=1)] for x,b in zip(xs,hi)]
    old=sum(map(len,xs));xs=nx
    if not all(map(len,xs)):xs=[];break
    if sum(map(len,xs))==old:break
  if not xs:continue
  for _ in range(3):
   # Exact type-slot point capacities, and additional single-row interval propagation.
   z=np.stack([ar[x].max(axis=0) for x in xs]);cap=qs@z
   if (cap<d).any():xs=[];break
   eq=(cap==d)&(d>0)
   if not eq.any():break
   nx=[x[(ar[x][:,eq]>=u[eq]).all(axis=1)] for x,u in zip(xs,z)];b=sum(map(len,xs));xs=nx
   if not all(map(len,xs)):xs=[];break
   if sum(map(len,xs))==b:break
  if not xs:continue
  ns=[g,o,len(tt)];cs=[]
  for t,x in zip(tt,xs):ns.extend((t,q[t],len(x)));cs.extend(map(int,ids[x]))
  print(*ns,*cs,file=fs);ncase+=1;ncols+=len(cs)
 fs.flush();print(g,len(oids),ncase,file=obs,flush=True);num+=ncase;print(g,'warm',len(oids),'exact domains',ncase,'columns',ncols,'duals',len(allY),'seconds',round(time.monotonic()-secs,2),flush=True)
print('TOTAL root count',min(N,len(reg)),'fresh cases',num)
