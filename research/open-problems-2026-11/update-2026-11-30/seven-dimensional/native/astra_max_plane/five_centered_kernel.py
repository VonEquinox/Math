"""File-backed exact GF(p) pivoting, a restartable alternative to in-memory 79/154 rank.
At each pass source is untouched. A complete smaller Schur complement becomes the
next source atomically; killing process in the middle can therefore lose ≤1 panel.
Inputs passed as k,D,p,ns,per,block,numpanels,path. Scratch must be unique per input."""
from pathlib import Path
import json,os,sys,time,resource
import numpy as np
from five_centered_even_blocks import make
def tail_kernel(A,p):
 R=A.copy().astype(np.int32);i=0;pv=[];free=[]
 for j in range(R.shape[1]):
  nz=np.flatnonzero(R[i:,j]);
  if not len(nz):free.append(j);continue
  k=i+int(nz[0]);R[[i,k]]=R[[k,i]]; R[i]=R[i]*pow(int(R[i,j]),-1,p)%p;v=R[:,j].copy();v[i]=0;R=(R-v[:,None]*R[i])%p;pv.append(j);i+=1
 B=np.zeros((R.shape[1],len(free)),dtype=np.int32);B[free]=np.eye(len(free),dtype=np.int32);B[pv]=-R[:i,free]%p;assert np.all((A.astype(np.int64)@B)%p==0);return B,pv,free
def save(p,z):
 q=p.with_suffix('.next');q.write_text(json.dumps(z));os.replace(q,p)
def runner(k,D,p,ns,per,budget,steps,w):
 W=Path(w);W.mkdir(parents=True,exist_ok=True);meta=W/'state.json';params=[k,D,p,ns,per]
 if not meta.exists():
  part=W/'initial.working';m,n=make(*params,seed=2834671,disk_file=part)
  # Protect the constant functional explicitly; keep new column order 1,..,n-1,0.
  MM=np.memmap(part,mode='r+',dtype=np.uint8,shape=(m,n))
  for i in range(0,m,96):
   block=MM[i:i+96].copy();MM[i:i+96,:-1]=block[:,1:];MM[i:i+96,-1]=block[:,0]
  MM.flush();del MM;src=W/'r0.bin';os.replace(part,src)
  save(meta,dict(params=params,m=m,n=n,startn=n,done=0,src=src.name))
 Q=json.loads(meta.read_text());assert Q['params']==params
 for it in range(steps):
  m,n,o=Q['m'],Q['n'],Q['done'];assert m>=n
  if n==0:return True
  if n<=512:
   rr=np.fromfile(W/Q['src'],np.uint8).reshape(m,n);B,pv,free=tail_kernel(rr,p)
   print('terminal total rank',o+len(pv),'nullity',len(free),'constant pivot',n-1 in pv,'nonzero white?',bool(np.any(B[-1,:])),flush=True)
   while o:
    prev=max(j for j in range(o) if (W/f'basis{j}.bin').exists());w=o-prev
    P=np.fromfile(W/f'basis{prev}.bin',np.uint8).reshape(w,len(B));N=np.empty((w,B.shape[1]),np.int32)
    for l in range(0,w,64): N[l:l+64]=(-P[l:l+64].astype(np.int64)@B.astype(np.int64))%p
    B=np.vstack([N,B]);o=prev
   B=np.vstack([B[-1],B[:-1]]);np.save(W/'raw_kernel.npy',B.astype(np.uint8));print('raw first rows nonzero indices',np.where(np.any(B,axis=1))[0][:10],flush=True)
   if len(free):
    V=make(k,D,p,128,0,seed=9827451).astype(np.int32)  # eliminate spurious sampled kernels on extra held-out directions
    chunks=[V[:,i:i+256]@B[i:i+256] for i in range(0,len(B),256)]
    C=sum(ch.astype(np.int64) for ch in chunks)%p;K,_,ff=tail_kernel(C,p);U=(B.astype(np.int64)@K)%p
    print('all available extra rows on each of 128 new directions: residual rank',len(free)-len(ff),'new nullity',len(ff),'nonzero white?',bool(np.any(U[0,:])),flush=True);np.save(W/'cross_kernel.npy',U.astype(np.uint8))
   return not len(free)
  b=min(budget,n);assert b*(p-1)**2+p<2**24;src=W/Q['src'];assert src.stat().st_size==m*n
  t=time.monotonic();f=open(src,'rb',buffering=2*1024*1024)
  count=lambda m,n,f:np.frombuffer(f.read(m*n),np.uint8).reshape((m,n))
  # Read at most 96 input rows at a time, keep only first b columns.
  P=np.empty((m,b),np.int32)
  for lo in range(0,m,96):
   hi=min(m,lo+96);P[lo:hi]=count(hi-lo,n,f)[:,:b]
  ix=np.arange(m,dtype=np.int32)
  for j in range(b):
   nz=np.flatnonzero(P[j:,j])
   if not len(nz):print('RANK DEFICIENCY AT',o+j,flush=True);return False
   q=int(nz[0])+j
   if q!=j:P[[j,q]]=P[[q,j]];ix[[j,q]]=ix[[q,j]]
   iv=pow(int(P[j,j]),-1,p);lead=(P[j,j:]*iv)%p
   for lo in range(j+1,m,512):
    hi=min(m,lo+512);sl=P[lo:hi,j:]
    sl[:]=(sl-sl[:,0,None]*lead)%p
  piv=ix[:b].copy();del P
  if n==b:
   Q.update(n=0,m=m-b,done=o+b,src=src.name);save(meta,Q)
   print(k,D,p,'FULL exact rank',o+b,'rows before final',m,'secs',round(time.monotonic()-t,2),flush=True);return True
  cut=np.ones(m,dtype=bool);cut[piv]=False
  Top=np.empty((b,n),np.uint8)
  for j,z in enumerate(piv):f.seek(int(z)*n);Top[j]=np.frombuffer(f.read(n),np.uint8)
  PP=Top[:,:b].astype(np.int32);I=np.eye(b,dtype=np.int32);E=I.copy()
  for j in range(b):
   q=j+int(np.flatnonzero(PP[j:,j])[0])
   if q!=j:PP[[q,j]]=PP[[j,q]];I[[q,j]]=I[[j,q]]
   inv=pow(int(PP[j,j]),-1,p);PP[j]=PP[j]*inv%p;I[j]=I[j]*inv%p
   v=PP[:,j].copy();v[j]=0;PP=(PP-v[:,None]*PP[j])%p;I=(I-v[:,None]*I[j])%p
  assert np.array_equal(PP,E)
  I=I.astype(np.float32);U=Top[:,b:].astype(np.float32);del Top;f.seek(0)
  rel=((I@U).astype(np.int32)%p).astype(np.uint8);rel.tofile(W/f'basis{o}.bin');del rel
  dst=W/f'r{o+b}.bin';part=W/'panel.working'
  with open(part,'wb',buffering=2*1024*1024) as out:
   for lo in range(0,m,80):
    hi=min(m,lo+80);row=count(hi-lo,n,f)[cut[lo:hi]]
    if not len(row):continue
    L=((row[:,:b].astype(np.float32)@I).astype(np.int32)%p).astype(np.float32)
    V=(L@U).astype(np.int32);V-=row[:,b:];np.negative(V,out=V);np.remainder(V,p,out=V);out.write(V.astype(np.uint8).tobytes())
  f.close();assert part.stat().st_size==(m-b)*(n-b);os.replace(part,dst)
  # Keep input until complete output + metadata are present. Only self-generated stage files.
  old=src;Q.update(n=n-b,m=m-b,done=o+b,src=dst.name);save(meta,Q);old.unlink()
  print('persisted',Q['done'],'of',Q['startn'],'new shape',Q['m'],Q['n'],'seconds',round(time.monotonic()-t,2),'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return None
if __name__=='__main__':
 v=runner(*map(int,sys.argv[1:8]),sys.argv[8]);sys.exit(1 if v is False else 0)
