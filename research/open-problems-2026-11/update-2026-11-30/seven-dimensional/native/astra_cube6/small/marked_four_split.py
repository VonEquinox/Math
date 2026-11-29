"""Split every unclosed 6D cut graph having a triangle on ONE full 4D template.
The marked triangle is chosen for efficiency only. 1004 actually realizable
labeled templates are considered before any occupancy/dual filtering.
Every output slot quota concerns an actual restriction, not a model-specific
or global layer-type assumption. They must be solved by a MIXED-group solver.
"""
from pathlib import Path
import numpy as np,itertools,collections,os,sys
S=[v for v in range(1,128) if v.bit_count()<=3];idx={v:i for i,v in enumerate(S)};EE=list(itertools.combinations(range(7),2));E=list(itertools.combinations(range(5),2));L=[1<<i for i in range(5)]+[(1<<i)|(1<<j) for i,j in E];jloc={v:i for i,v in enumerate(L)}
with open('local4-7-15.dat') as f:
 n,nt=map(int,next(f).split());masks=list(map(int,next(f).split()));T=np.zeros((nt,35),np.int32)
 for i,l in enumerate(f):
  x=list(map(int,l.split()));assert x[-1]==-1
  for j,c in zip(x[:-1:2],x[1::2]):T[i,j]=c
assert (n,nt)==(65,1004) and np.all(T.sum(axis=1)==15)
code=np.full(32768,-1,dtype=np.int16);code[masks[:35]]=np.arange(35)
pis=[]
for mark in itertools.combinations(range(7),3):
 bl=[mark]+[(k,) for k in range(7) if k not in mark];bl.sort(key=lambda z:min(z));inv={i:j for j,b in enumerate(bl) for i in b};cutidx=[(-1 if inv[a]==inv[b] else E.index(tuple(sorted((inv[a],inv[b]))))) for a,b in EE];rr=[]
 for l in L:
  v=sum(1<<i for j,b in enumerate(bl) if l>>j&1 for i in b)
  if v.bit_count()>3:v^=127
  rr.append(idx[v]);
 ti=sum(1<<j for j,z in enumerate(cutidx) if z<0);assert ti.bit_count()==3;pis.append((ti,cutidx,rr))
H=np.fromfile('nonedge.bin','<u8');geom={};G={};
for ln in open('six7.graphs'):
 g,m,e,o,n,*d=map(int,ln.split());G[g]=(m,e,np.array(d,np.int32))
closed=set()
for q in sys.argv[2:]:
 for ln in open(q):
  if ' cert 1 ' in ln:closed.add(int(ln.split()[0]))
price=collections.defaultdict(list)
for l in open('warm7.ids.w'):
 g,*y=map(int,l.split());price[g].append(y)
out=open('all-tri7-split.in','w');ledger=open('all-tri7-split.log','w');groups=cases=surv=0
for ln in open(sys.argv[1]):
 x=list(map(int,ln.split()));g=x[0];
 if g in closed:continue
 assert x[2]==1 and x[5]==len(x)-6;I=np.array(x[6:]);m,Ecnt,d=G[g];h=18-Ecnt;edge=[j for j in range(21) if m>>j&1];best=None;A=np.stack([(H[I]>>i)&1 for i in range(63)],axis=1).astype(np.int32)
 for pi,(tri,ec,rr) in enumerate(pis):
  if tri&m!=tri:continue
  fix=np.bincount([25+ec[j] for j in edge if ec[j]>=0],minlength=35);q=T-fix;st=(q>=0).all(axis=1);sy=code[A[:,rr]@(1<<np.arange(15))];cnt=np.bincount(sy[sy>=0],minlength=35);st&=np.all(q[:,cnt==0]==0,axis=1);options=np.flatnonzero(st);score=(len(options),sum(np.max(q[options],axis=0)*cnt) if len(options) else 0,pi)
  if best is None or score<best[0]:best=(score,options,sy.copy(),q.copy())
 assert best is not None;(no,score,pi),o,sy,Q=best;cases+=len(o);groups+=1
 Y=list({tuple(y) for y in price[g]});Y.extend(np.eye(63,dtype=np.int32).tolist());Y.extend([d,d*d,np.ones(63,dtype=np.int32)]);Y=np.array(Y,np.int32);assert Y.min()>=0 and 63*int(Y.max())*18<2**31;val=A@Y.T;target=Y@d;dom={t:np.where(sy==t)[0] for t in range(35) if np.any(sy==t)};b4=after=0
 for oi in o:
  q=Q[oi];tt=np.flatnonzero(q);ct=q[tt];assert np.sum(ct)==h;js=[dom[t] for t in tt];b4+=1
  for _ in range(5):
   hi=np.stack([np.max(val[j],axis=0) for j in js]);gap=ct@hi-target
   if np.min(gap)<0:js=[];break
   nx=[j[np.all(val[j]>=b-gap,axis=1)] for j,b in zip(js,hi)]
   if not all(len(j) for j in nx):js=[];break
   was=sum(map(len,js));js=nx
   if sum(map(len,js))==was:break
  if not js:continue
  w=[g,int(oi),len(tt)];s=[]
  for t,c,j in zip(tt,ct,js):w.extend([int(t),int(c),len(j)]);s.extend(I[j].tolist())
  print(*w,*s,file=out);after+=1
 surv+=after;print(g,pi,no,b4,after,file=ledger,flush=True);out.flush()
print('whole cut graphs with a triangle',groups,'full labeled materializations after fixed local cuts/empty bins',cases,'mixed domains after integer prices',surv)
