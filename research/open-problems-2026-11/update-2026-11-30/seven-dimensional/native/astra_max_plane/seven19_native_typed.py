"""Float-free native p=3 profile preparation. Each graph order simply refines labelled choices, never requires a symmetric solution."""
from pathlib import Path
import sys, numpy as np,subprocess,tempfile,os
from itertools import combinations,product
from seven19_double_fold import merged
from seven_pack_sat import charges
def make(f,z,order=None):
 J=np.load(f);g=int(f.stem[1:]);r=J['req'].astype(int);t=int(J['remainder']);T=J['types'].astype(int);q=J['quota'].astype(int);V=J['v'].astype(int);E=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];la=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)]);a=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);U=np.full(len(T),t);W=[];rhs=[];Q=V;cc=[]
 for x,c in zip(a.T,r):W.append(x);rhs.append(c)
 for x,c,e in zip(a.T,r,J['excess'][la-1]):W.append(-x);rhs.append(-int(c+e))
 for e in E:
  i,k=e;vs=np.c_[Q[:,[j+1 for j in range(8)if j not in e]],Q[:,i+1]+Q[:,k+1]];v=np.sort(vs,axis=1);cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
 for e,f0 in combinations(E,2):
  vs=np.stack([Q[:,np.array(b)+1].sum(axis=1)for b in merged(e,f0)],axis=1);v=np.sort(vs,axis=1);cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
 H=np.stack(cc);target=np.array([7-len(E)]*len(E)+[8-len(E)]*(len(cc)-len(E)));W+=cc;rhs+=target.tolist()
 C=np.array([charges(tuple(v),sorted(E))for v in V]);U[np.max(C,axis=1)==2]=0
 for x in C.T:W.append(-(x>0).astype(int));rhs.append(-2)
 for i,c in enumerate(q):W.append((T==i).astype(int));rhs.append(c);W.append(-(T==i).astype(int));rhs.append(-c)
 tt=np.stack(list(product(range(3),repeat=len(target))));P=np.vstack([tt@H,W]);d=np.r_[tt@target,rhs];G=[T==i for i in range(len(q))];uf=U>0
 for it in range(4):
  if any(not np.any(uf&on)for on in G):return False
  mt=np.stack([P[:,uf&on].max(axis=1)for on in G],axis=1);budget=mt@q-d
  if min(budget)<0:return False
  for i in range(len(P)):
   df=mt[i,T]-P[i];U=np.minimum(U,np.where(df>0,budget[i]//np.maximum(1,df),t))
  if np.array_equal(uf,U>0):break
  uf=U>0
 il=np.flatnonzero(U);w=np.stack(W);dem=np.array(rhs);minima=w[:,il].min(axis=1);w=w-minima[:,None];dem=dem-t*minima;ok=dem>0;w=w[ok];dem=dem[ok]
 # The C++ grouping may have several coefficient orbits with a common three-layer signature. Keep the summed quota equations above when so.
 quant=q.copy()
 for i in range(len(q)):
  if len({(int(v[0]),*sorted(v[1:]))for v in V[uf&(T==i)]})>1:quant[i]=-1
 if order is None:
  ds=[sum(i in e for e in E)for i in range(8)];order=[int(np.argmax(ds))]
  while len(order)<8:
   rem=[i for i in range(8)if i not in order];order.append(max(rem,key=lambda i:(sum(tuple(sorted((i,k)))in E for k in order[:2]),sum(tuple(sorted((i,k)))in E for k in order),ds[i])))
 cols=J['bits'].view('<u8').reshape(-1,2)
 with z.open('w')as out:
  print(g,t,len(il),len(w),len(q),file=out);print(*order,file=out);print(*r,file=out);print(*dem,file=out);print(*quant,file=out)
  for i in il:
   lo,hi=map(int,cols[i]);v=(lo+(hi<<64))>>1
   print(i,min(int(q[T[i]]),U[i]),T[i],*V[i],v%(1<<64),v>>64,*w[:,i],file=out)
 return True
if __name__=='__main__':
 src,outd=map(Path,sys.argv[1:3]);outd.mkdir(exist_ok=True,parents=True);g=sys.argv[3];cap=sys.argv[4];sf=sys.argv[5]if len(sys.argv)>5 else None
 for f in sorted(src.glob('type*/g'+g+'.npz'),key=lambda p:p.stat().st_size):
  ff=outd/(f.parent.name+'.log')
  if ff.exists()or(sf and f.parent.name not in sf.split(',')):continue
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   z=Path(td)/'x';res=make(f,z);ms='NO quota and joint restrictions\n'
   if res:ms=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chainfast'),z,'100000000',cap],check=True,capture_output=True,text=True).stdout
   ff.write_text(ms);print(f.parent.name,ms.strip(),flush=True)
