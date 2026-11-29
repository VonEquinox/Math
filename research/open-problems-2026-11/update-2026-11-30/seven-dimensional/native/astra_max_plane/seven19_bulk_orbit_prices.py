"""A single labelled quotient-direction price simultaneously excludes many different Fourier-signature multiplicities. Only integer dot products, no solver status trusted. Also creates memory-mapped integer option atlas."""
from pathlib import Path
import numpy as np,json,sys,os
from collections import Counter
def pack(f):
 f=Path(f);meta=f.with_suffix('.packed');bin0=f.with_suffix('.i8')
 if meta.exists()and bin0.exists():return meta
 text=f.read_text();key='"options":';pos=text.index(key);beg=pos+len(key);assert text[beg]=='{';i=beg+1;dec=json.JSONDecoder();offs={};t=0;temp=bin0.with_suffix('.partial-i8')
 with temp.open('wb')as out:
  while text[i]!='}':
   h,i=dec.raw_decode(text,i);assert text[i]==':';rows,i=dec.raw_decode(text,i+1);a=np.array(rows,dtype='int16');assert not len(a)or (a.min()>=-127 and a.max()<=127);offs[h]=[t,t+len(a)];t+=len(a);a.astype('int8').tofile(out)
   if text[i]==',':i+=1
   else:assert text[i]=='}';break
 os.replace(temp,bin0);J=json.loads(text[:beg]+'{}'+text[i+1:]);del J['options'];J['offs']=offs;meta.write_text(json.dumps(J,separators=(',',':')));return meta
def get(f):
 meta=pack(f);J=json.loads(meta.read_text());d=len(J['target']);b=np.memmap(meta.with_suffix('.i8'),mode='r',dtype='i1').reshape(-1,d);O=J.pop('offs');J['options']={i:b[l:r]for i,(l,r)in O.items()};return J
_price_cache={}
def scan_exact(B,v):
 if not len(B):return -10000000000
 nz=np.flatnonzero(v)
 if not len(nz):return 0
 if len(nz)<=6:
  u=np.zeros(len(B),dtype=np.int64)
  for i in nz:u+=B[:,i].astype(np.int64)*v[i]
  return int(u.max())
 return max(int((B[q:q+2048]@v).max())for q in range(0,len(B),2048))
def bulk(fname,dr,lim):
 J=get(fname);O=J['options'];dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);P=len(J['layers']);d=len(J['target']);D0=np.array(J['target']);row=J['profiles'];M=len(row);Ix=max(map(int,O))+1;depth=max(len(L)for e,L in row);qi=np.zeros((M,depth),dtype='int16');qn=np.zeros_like(qi);D=np.zeros((M,len(D0)+P),dtype='int64')
 for k,(e,L)in enumerate(row):
  for j,(i,v) in enumerate(L):qi[k,j]=i;qn[k,j]=v
  D[k]=np.r_[D0,-D0[:P]-np.array(e)[J['layers']]]
 Y=Counter();todo=set(range(M))
 def pars(tr):
  if tr[0]=='p':Y[tuple(tuple(v)for v in tr[1])]+=1
  if tr[0]=='s':pars(tr[3]);pars(tr[4])
 for f in sorted(dr.glob('case*.json')):
  z=json.loads(f.read_text());i=int(f.stem[4:]); 
  if z['st']=='NO':todo.remove(i);pars(z['tree'])
  elif z['st']=='yes':todo.remove(i)
 st=len(todo);zy=0
 key0=str(Path(fname).resolve());c0=_price_cache.setdefault(key0,{})
 if len(c0)>640:c0.clear()
 for ss,freq in Y.most_common(lim):
  if not todo:break
  y=np.zeros(D.shape[1],dtype='int64')
  for j,v in ss:y[j]=v
  cs=y[:d].copy();cs[:P]-=y[d:];qt=c0.get(ss)
  if qt is None:qt=np.full(Ix,-(1<<59),dtype='int64');c0[ss]=qt
  active=np.unique(qi[list(todo)].reshape(-1));
  for i in active:
   if qt[i]==-(1<<59):qt[i]=scan_exact(O[str(i)],cs)if str(i)in O else 0
  assert sum(map(abs,map(int,y)))*max(200,int(np.abs(D).max()))*16<2**60
  rows=np.fromiter(todo,dtype=np.int32);dd=(qt[qi[rows]]*qn[rows]).sum(axis=1)-D[rows]@y;new=set(map(int,rows[dd<0]))
  for k in new:
   fd=dr/f'case{k:04d}.json';tmp=fd.with_suffix('.pricepart');tmp.write_text(json.dumps({'st':'NO','tree':['p',ss],'pooled':True},separators=(',',':')));os.replace(tmp,fd)
  todo-=new;zy+=bool(new)
 print(J['graph'],'pool',len(Y),'eligible',st,'remaining',len(todo),'effective prices',zy,flush=True);return todo
if __name__=='__main__':bulk(sys.argv[1],sys.argv[2],int(sys.argv[3]))
