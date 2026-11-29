"""All 98 layer/signature multisets of seven-cut 5D17/7 normalized including true wedges, exposed to complete individual 31-point and every coordinate-diagonal lower constraint. Output exact disjunctive integer price trees or certified positive original masks. No invariance imposed on original solutions."""
from pathlib import Path
from itertools import combinations
import json,numpy as np,sys,time,os
from five7_cut_frontier import gen
from seven19_orbit_integer import solve
P=Path(__file__).resolve().parent
def make(cg,cap=4):
 A,C,H=gen();I=np.flatnonzero(C==0);K={v:j for j,v in enumerate(H)};J0=[K[(1,*[int(i in e)for i in range(6)])]for e in cg];r=7-A[J0].sum(axis=0);lev=np.array([min(s.bit_count(),6-s.bit_count())-1 for s in range(1,32)]);Q=np.eye(3,dtype=int)[lev];Z=A@Q;c=len(cg);full=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text());sigs=list(map(tuple,full['types']));qset=[sigs.index(tuple(u))for u in Z[I]];pn=17-c;O={};N={};sec=5;d=r.tolist();F=[A[I]];blk=[1];SF=[];D=[];native=np.array([sum(1<<int(h)for h in np.flatnonzero(A[i]))for i in I],dtype=np.uint64)
 def rec(j):
  if j==6:
   dim=len(blk)-1
   if not 1<=dim<=4:return
   M=sum(1<<(s-1)for s in range(1,32)if all((s&m)in(0,m)for m in blk));intr=sum(any(m>>i&1 and m>>j&1 for m in blk)for i,j in cg);lf=[0,7,11,13,15][dim];aa,bb={1:(1,7),2:(1,21),3:(3,50),4:(3,55)}[dim];z=np.bitwise_count(native&np.uint64(M));neg=z==0;cut=z==1<<(dim-1);SF.extend((-neg.astype(np.int8),cut.astype(np.int8)-aa*neg));D.extend([lf-(17-intr),bb-aa*(17-intr)-(c-intr)]);return
  for k in range(len(blk)):blk[k]|=1<<j;rec(j+1);blk[k]^=1<<j
  blk.append(1<<j);rec(j+1);blk.pop()
 rec(1);G=np.stack(SF,axis=1);# only omit constraints individually trivial for every choice
 keep=(pn*G.min(axis=0)<D);F.append(G[:,keep]);d+=np.array(D)[keep].tolist();X=np.concatenate(F,axis=1);npnt=len(lev);eligible=(X+(pn-1)*np.max(X,axis=0)>=d).all(axis=1);zz=np.array(qset)
 for j in range(len(sigs)):
  u=(zz==j)&eligible;O[str(j)]=X[u].tolist();N[j]=I[u].tolist()
 L=[]
 for x in full['options']:
  if sum(v for s,v in zip(sigs,x)if sum(s)<12)>min(2*c-10,3*c-17):continue
  e=np.array(x)@np.array(sigs)+np.array((2,8,6))*c-7*np.array((6,15,10));assert e.min()>=0;L.append((e.tolist(),[(j,n)for j,n in enumerate(x)if n]))
 return {'options':O,'profiles':L,'target':d,'layers':lev.tolist()},N,H,A,J0
if __name__=='__main__':
 raw=sys.argv[1];cg=([tuple(map(int,z))for z in raw[1:].split(',')]if raw[:1]=='G'else [tuple(sorted((i,(i+1)%6)))for i in range(6)]+[tuple(map(int,z))for z in raw.split(',')]);J,ix,H,A,st=make(cg);dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);print('number profiles',len(J['profiles']),'dimensions',len(J['target']),flush=True);(dr/'geometry.json').write_text(json.dumps({**J,'cutgraph':cg},separators=(',',':')));sec=float(sys.argv[3]);R=Counter()if False else {};idx=range(len(J['profiles']))if len(sys.argv)<5 else list(map(int,sys.argv[4].split(',')))
 for k in idx:
  f=dr/f'case{k:04d}.json';old=json.loads(f.read_text())if f.exists()else None
  if old and old['st']in('yes','NO'):continue
  out=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(out,separators=(',',':')));R[out['st']]=R.get(out['st'],0)+1
  if out['st']=='yes':
   ids=np.concatenate([np.array(ix[i],dtype=int)for i,c in J['profiles'][k][1]]);chosen=st+[int(ids[j])for j,v in out['wit']for _ in range(v)];assert len(chosen)==17 and np.min(A[chosen].sum(axis=0))>=7;dest=P/'certificate_examples'/(('five_G_'+raw[1:].replace(',','-')if raw[:1]=='G'else 'five_C6_c'+str(len(cg)))+'_native.json');dest.write_text(json.dumps([H[x]for x in chosen],separators=(',',':'))+'\n');print('NATIVE YES',k,len(cg),flush=True);break
  if k%10==0:print(k,out['st'],out.get('nodes',0),flush=True)
 print('run summary',R,flush=True)
