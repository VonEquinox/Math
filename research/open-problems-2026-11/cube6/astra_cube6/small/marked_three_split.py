"""Split every triangle-free cut graph with a 4-cycle on ONE complete actual
3D fourteen-plane seven-cover (7035 literal templates, including proper subtraces
and possible empty). Every noncut residual is charged on its literal restriction.
The one marked C4 can be chosen arbitrarily after looking at all possible marks.
All pricing follows only from integer dual certificates on the initial 63 rows.
"""
from itertools import combinations
import numpy as np,sys,collections,os
V=[x for x in range(1,128) if x.bit_count()<=3];idx={x:j for j,x in enumerate(V)};E=list(combinations(range(7),2));L=[1<<i for i in range(4)]+[1|(1<<j) for j in (1,2,3)];I={x:i for i,x in enumerate(L)};e4=list(combinations(range(4),2))
f=open('local3-raw7-14.dat');nr,nT=map(int,next(f).split());H=list(map(int,next(f).split()));assert(nr,nT)==(40,7035);code=np.full(128,-1,np.int16);code[H]=np.arange(40);T=np.zeros((nT,len(H)),np.int32)
for i,l in enumerate(f):
 a=list(map(int,l.split()));assert a[-1]==-1
 for j,c in zip(a[:-1:2],a[1::2]):T[i,j]=c
assert np.all(T.sum(axis=1)==14);hcuts={e:int(code[sum(1<<i for i,v in enumerate(L) if (v>>e[0]^v>>e[1])&1)]) for e in e4};marks=[]
for pi,mark in enumerate(combinations(range(7),4)):
 b=[mark]+[(i,) for i in range(7) if i not in mark];b.sort(key=min);inv={i:j for j,bb in enumerate(b) for i in bb};ec=[-1 if inv[a]==inv[d] else hcuts[tuple(sorted((inv[a],inv[d])))] for a,d in E];sm=sum(1<<i for i,x in enumerate(ec) if x<0);rr=[]
 for v in L:
  x=sum(1<<i for j,bb in enumerate(b) if v>>j&1 for i in bb);x=x if x.bit_count()<=3 else x^127;rr.append(idx[x])
 marks.append((sm,np.array(ec),rr))
H6=np.fromfile('nonedge.bin','<u8');G={a[0]:(a[1],a[2],np.array(a[5:],np.int32)) for l in open('six7.graphs') if(a:=list(map(int,l.split())))};warm=collections.defaultdict(list)
for l in open('warm7.ids.w'):
 g,*y=map(int,l.split());warm[g].append(y)
closed={int(l.split()[0]) for l in open('six7-feas0.log') if ' cert 1 'in l};tc=[sum(1<<E.index(z) for z in combinations(s,2)) for s in combinations(range(7),3)]
fn=sys.argv[1];only=set(map(int,sys.argv[2:]));out=open(fn+'.in','w');fo=open(fn+'.marks','w');total=passed=0
init={}
if os.getenv('CYCLE_INPUT'):
 for ln in open(os.environ['CYCLE_INPUT']):
  w=list(map(int,ln.split()));assert w[2]==1 and w[5]==len(w)-6;init[w[0]]=np.array(w[6:],int)
for g,(m,c,d) in G.items():
 if only and g not in only or g in closed or any(m&t==t for t in tc):continue
 cand=[i for i,(mm,ec,rr) in enumerate(marks) if (mm&m).bit_count()==4]
 if not cand:continue
 
 if init and g not in init:continue
 ix=init[g] if init else np.load(f'six7-col1/g{g}.npy');A=np.stack([(H6[ix]>>i)&1 for i in range(63)],axis=1).astype(np.int32);best=None;ee=[j for j in range(21) if m>>j&1];h=18-c
 for pi in cand:
  sm,ec,rr=marks[pi];fix=np.bincount([ec[j] for j in ee if ec[j]>=0],minlength=40);q=T-fix;sy=code[A[:,rr]@(1<<np.arange(7))];assert sy.min()>=0
  cnt=np.bincount(sy,minlength=40);op=np.flatnonzero((q>=0).all(axis=1)&(q[:,cnt==0]==0).all(axis=1));sc=(len(op),sum(np.max(q[op],axis=0)*cnt) if len(op) else 0,pi)
  if best is None or sc<best[0]:best=(sc,op,sy.copy(),q.copy())
 (_,_,pi),ops,sy,Q=best;Y=list({tuple(x)for x in warm[g]});Y.extend(np.eye(63,dtype=np.int32).tolist());Y.extend([d,d*d,np.ones(63,np.int32)]);Y=np.array(Y,np.int32);assert 63*int(Y.max())*18<2**31 and Y.min()>=0;price=A@Y.T;D=d@Y.T;dom={t:np.flatnonzero(sy==t) for t in range(40) if np.any(sy==t)};pos=0
 for o in ops:
  q=Q[o];gt=np.flatnonzero(q);ct=q[gt];assert ct.sum()==h;js=[dom[t] for t in gt]
  for rep in range(5):
   hi=np.stack([np.max(price[j],axis=0) for j in js]);gap=ct@hi-D
   if gap.min()<0:js=[];break
   jj=[j[np.all(price[j]>=p-gap,axis=1)] for p,j in zip(hi,js)]
   if not all(len(z) for z in jj):js=[];break
   change=sum(len(z)for z in js)!=sum(len(z)for z in jj);js=jj
   if not change:break
  if not js:continue
  head=[g,int(o),len(ct)];vs=[]
  for t,v,j in zip(gt,ct,js):head.extend([int(t),int(v),len(j)]);vs.extend(ix[j].tolist())
  print(*head,*vs,file=out);pos+=1
 total+=len(ops);passed+=pos;print(g,pi,len(ops),pos,file=fo,flush=True);out.flush();print(g,'four-cycle templates',len(ops),'after point prices',pos,flush=True)
print('TOTAL',total,'->',passed)
