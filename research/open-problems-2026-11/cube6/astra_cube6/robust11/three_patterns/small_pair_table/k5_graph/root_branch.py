"""Flat-occupancy and slicing lower bounds as extra valid integer constraints; zero with caps remains open. Case sizes only bound time proposals, never give outcomes."""
import sys,json,subprocess,os
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import numpy as np
p=Path(__file__).resolve().parent;oo=Path(sys.argv[2]).resolve();BINARY=sys.argv[3];threshold=int(sys.argv[4]);cap=int(sys.argv[5]);scope=set(map(int,sys.argv[6:]));stuff=(p/'prepare.py').read_text().split('# 10 BB edges simple')[0];exec(stuff);G=json.loads((oo/'graphs.json').read_text())
def mark(J,masks,g,need,r):
 n=len(J);C=col[J];L={}
 def add(mask,l,u):
  if l<=0 and u>=r:return
  if not len(mask):return
  k=np.packbits(mask).tobytes();a,b=L.get(k,(0,r));L[k]=(max(a,int(l)),min(b,int(u)))
 for v in range(64):
  if need[v]:add(((C>>np.uint64(v))&1).astype(bool),need[v],r)
 add(np.ones(n,dtype=bool),r,r)
 def cutcond(W,req,always=False):
  w=vwt(C,W);lo=int(w.min());hi=int(w.max());slack=r*hi-req
  if slack<0:raise ValueError((slack,'weighted all-domain'))
  if not always and slack>=r*max(1,hi-lo):return
  for x in np.unique(w):
   if x==hi:continue
   wbool=w<=x;ub=slack//(hi-x)
   if ub<r and (ub<=3 or slack<=25 or always):add(wbool,0,ub)
 for dim,reach,b,ww in part:
  ec=sum(bool(t&reach)for t in masks);trueb=b-ec
  if trueb>0:
   mm=(C&np.uint64(reach))!=0
   if not np.any(mm) or trueb>r:raise ValueError((trueb,'flat occupancy'))
   if np.any(~mm):add(mm,trueb,r)
  if dim>=3:
   W={w:sum(1<<i for i in V if t>>i&1 and need[i])for w,t in ww.items()};b1=sum(need[i]*w for w,t in W.items()for i in V if t>>i&1)
   if b1>=60*(r-3):cutcond(W,b1,dim==6)
 for W in [cs,{1:A}]:
  W={w:y&sum(1<<s for s in V if need[s])for w,y in W.items()};D0=sum(need[v]*w for w,t in W.items()for v in V if t>>v&1);cutcond(W,D0,True)
 # Because case row encodings only take positive subset indices, normalize complements to smaller supports with the exact quota sum x_i=r.
 D={}
 for by,(l,u)in L.items():
  v=np.unpackbits(np.frombuffer(by,dtype=np.uint8))[:n].astype(bool)
  if v.sum()>n//2:v=~v;l,u=r-u,r-l
  ix=tuple(np.flatnonzero(v).tolist());a,b=D.get(ix,(0,r));D[ix]=(max(a,l),min(b,u))
 for ix,(l,u)in D.items():
  if l>u or not ix and l>0:raise ValueError((l,u,'empty row/cap'))
 # Total included independently, as the solver's model also uses exact extension cardinality.
 D[tuple(range(n))]=(r,r)
 return [(list(ix),l,u)for ix,(l,u)in D.items()if ix and(l>0 or u<r)]
z=[]
for i,remaining,steps in sorted(json.loads((oo/'lp.json').read_text()),key=lambda x:x[2][-1]):
 if scope and i not in scope:continue
 n=steps[-1]
 if n==0 or n>threshold:continue
 a=json.loads((oo/f'{i}.json').read_text());r=a['r'];J=np.fromfile(oo/f'{i}.lp.i32',np.int32);assert len(J)==n
 with TemporaryDirectory(prefix='k5-root-')as tmp:
  try:R=mark(J,a['cuts'],i,a['needs'],r)
  except ValueError as er:print('PRUNED',i,'by exact class/flat',er,flush=True);(oo/f'{i}.branch').write_text('Flat exact contradiction '+repr(er));continue
  ff=Path(tmp)/'case';ff.write_text(f'{n} {r} {len(R)}\n'+''.join(' '.join(map(str,[l,u,len(ix),*ix]))+'\n'for ix,l,u in R))
  res=subprocess.run([BINARY,ff,str(cap)],capture_output=True,text=True);assert res.returncode==0,(i,res.stderr)
  st=res.stdout.strip().splitlines()[0];print('branch',i,'r',r,'candidate',n,'constraints',len(R),st,flush=True)
  if st.endswith('YES 1'):
   loc=list(map(int,res.stdout.strip().splitlines()[-1].split()[1:]));masks=a['cuts']+list(map(int,col[J[loc]]));assert len(masks)==13 and all(sum(m>>v&1 for m in masks)>=5 for v in V if v!=3)
   (p/'G5-positive-masks.json').write_text(json.dumps(masks));break
  if 'complete 1 YES 0'in st:(oo/f'{i}.branch').write_text(st)
