from verify_seven_syndrome import *
from functools import lru_cache
from pathlib import Path
import numpy as np,struct,mmap,subprocess
P0=Path(__file__).resolve().parent
def null(a,n):
 m=[list(map(lambda v:int(v)%3,row))for row in a];j=0;piv=[]
 for i in range(n):
  k=next((k for k in range(j,len(m))if m[k][i]),None)
  if k is None:continue
  m[j],m[k]=m[k],m[j];s=pow(m[j][i],-1,3);m[j]=[(s*v)%3 for v in m[j]]
  for k in range(len(m)):
   if k!=j and m[k][i]:s=m[k][i];m[k]=[(x-s*y)%3 for x,y in zip(m[k],m[j])]
  piv.append(i);j+=1
 out=[]
 for k in set(range(n))-set(piv):
  x=[0]*n;x[k]=1
  for j,i in enumerate(piv):x[i]=-m[j][k]%3
  out.append(x)
 return np.array(out,dtype=np.int64).reshape(len(out),n)
def prep(j):
 H=np.vstack((np.array(P,dtype=np.int64),np.ones((1,35),dtype=np.int64)));J=(1<<j)-1
 L=null(H[:,[i for i,u in enumerate(U)if not u&J]].T,16);d=L.shape[0];HH=(L@H)%3;ww=np.array([3**k for k in range(d)],dtype=np.int64);g=ww@HH
 code=str(d)+'\n'+'\n'.join(f'{k} {(u&J).bit_count()}'for k,u in zip(g,U));file=Path(f'/tmp/euler-marked15-q{j}.bin');z=subprocess.run([P0/'marked_dist',file],input=code,text=True,capture_output=True,check=True);print('marked',j,z.stdout.strip(),flush=True)
 mp=[];labels=[]
 for jj in itertools.combinations(range(7),j):
  order=list(jj)+[k for k in range(7)if k not in jj];im=[U.index(sum(1<<order[i]for i in range(7)if u>>i&1))for u in U]
  M=np.zeros((d,36),dtype=np.int64);M[:,im]=-(L[:,:15]@np.array(P));M[:,35]=L[:,15];mp.append(M);labels.append(list(jj))
 return labels,np.array(mp),ww,np.memmap(file,dtype='u1',mode='r')
def apply(Cut,data,prepared):
 X=[];Xsd=[];frr=collections.Counter()
 for line in data:
  row=list(map(int,line.split()));q,tot=row[:2];H=[raw[k]for k in row[3:3+q]];h=25-Cut-q
  s,b,t=[sum((z&layer[k]).bit_count()for z in H)+h*(3,9,12)[k]+Cut*(2,10,20)[k]-10*layer[k].bit_count()for k in range(3)];assert s+b+t==tot
  freq=np.array([sum(z.bit_count()-2*(z&charm[k]).bit_count()for z in H)for k in W4+W6])
  f=dict(zip(W4+W6,freq.tolist()));dd=degrees(f,(s,b,t),off);assert dd is not None
  r=[(10+f[127^u]-b+s+t-2*sum(dd[k]for k in range(7)if u>>k&1))//4 for u in U]+[t%3];X.append(r);Xsd.append((s,b,t,dd))
 X=np.array(X,dtype=np.int64);valid=np.ones(len(X),dtype=bool);best=np.zeros(len(X),dtype=int)
 for sz,(labels,M,w,dist)in prepared.items():
  n=0;mmax=-999;gaps=[]
  for j,la in enumerate(labels):
   ix=((X@M[j].T)%3)@w;price=dist[ix];comp=set(range(7))-set(la)
   up=np.array([min(3*t-max(0,sum(max(0,d[k])for k in comp)-s),sum(min(t,b+d[k])for k in la),3*t)for s,b,t,d in Xsd])
   gaps.append(price.astype(np.int16)-up);valid &= (price<=up);mmax=max(mmax,(price-up).max());n+=int(np.sum(price>up))
  gap=np.max(gaps,axis=0);best=np.maximum(best,gap);print('cuts',Cut,'mark size',sz,'failed marked tests',n,'whole high strata excluded',int(np.sum(gap>0)),'combined left',int(valid.sum()),'maximum strict margin',mmax,flush=True)
 print('CUT TOTAL',Cut,len(X),int(valid.sum()),flush=True)
if __name__=='__main__':
 raw=[z[0]for z in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(P0.parent/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())]
 layer=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==k)for k in(1,2,3)];charm={u:sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in off}
 d={j:prep(j)for j in (1,2,3)}
 for c in (8,9):apply(c,(P0.parent/f'short_sparse/s{c}.in').open(),d)
