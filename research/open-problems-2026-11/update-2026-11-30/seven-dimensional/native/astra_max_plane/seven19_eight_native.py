"""Recover broad nonresponding rows from original 1490 coefficient data. Final separation is integer; discovery restrictions and cached contributing columns are not treated as proof."""
from pathlib import Path
from itertools import combinations
import numpy as np,sys,ctypes,json
from scipy.optimize import linprog
from seven19_graph_transfer import forbidden_fold,E
P=Path(__file__).resolve().parent
rawtype=np.dtype([('a','<u8'),('b','<u8'),('f','<u2')])
def setup(r,g,base):
 G=[e for i,e in enumerate(E)if g>>i&1];s1=[sum(1<<s for s in range(1,128)if(s>>i^s>>j)&1==0)for i,j in G];s2=[u&v for u,v in combinations(s1,2)];F=sorted(set(forbidden_fold(g))|set(s2));kk=Path(base).read_text().splitlines();_,nf,*rest=map(int,kk[0].split());rows=kk[nf+1:];assert len(rows)==1490
 with (r/f'{g}.native-in').open('w')as f:
  print(len(rows),len(F),file=f)
  for v in F+s1+s2:print(v%(1<<64),v>>64,file=f)
  for ln in rows:print(ln,file=f)
 return s2
def native(r,g,base,check=False):
 s2=setup(r,g,base)
 if not (r/f'{g}.raw').exists():return
 cd=ctypes.CDLL(str(r/'native.so'));C=np.ctypeslib.ndpointer(dtype='int32',flags='C_CONTIGUOUS');cd.prices.argtypes=[C,ctypes.c_int,C,C];nn=cd.load(str(r/f'{g}.raw').encode());A=np.memmap(r/f'{g}.raw',dtype=rawtype,mode='r');assert len(A)==nn;NB=144;idx=np.zeros(NB,'i4');best=idx.copy()
 def get(ids):
  z=A[ids];ar=np.column_stack([z['a'],z['b']]);x=np.unpackbits(ar.copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];return np.column_stack([x,((z['f'][:,None]>>np.arange(10))&1)]).astype(float)
 L=np.fromfile(r/f'{g}.keep',dtype='<i4');req=np.fromfile(r/f'{g}.need','i1').reshape(-1,127);key=np.fromfile(r/f'{g}.key','<i4').reshape(-1,8);ss=[int(a,16)for a in(r/f'{g}.sources').read_text().splitlines()];prices={};ysfile=r/f'{g}.native-cert.json';cache=[];ids=np.unique(np.linspace(0,nn-1,1850,dtype=np.int32));AA=get(ids)
 for li in L:
  h=[ss[j]for j in key[li]];q=np.r_[req[li],[max(0,4-sum((x&f).bit_count()==16 for x in h))for f in s2]].astype('i4');sol=False
  if check:
   sol=False
   for y in json.loads(ysfile.read_text()).values():
    y=np.array(y,'i4');cd.prices(y,NB,idx,best);gap=q@y-6*max(best);sol|=gap>0
   print('native terminal',li,sol,flush=True);continue
  for y,m in cache:
   if q@y>6*m:sol=True;break
  for t in range(170):
   if sol:break
   B=np.c_[AA,-np.ones(len(AA))];v=linprog(np.r_[-q,6],A_ub=B,b_ub=np.zeros(len(B)),A_eq=[np.r_[np.ones(137),0]],b_eq=[1],bounds=(0,None),method='highs-ds');assert v.success
   if v.fun> -1e-8:break
   y=np.maximum(0,np.rint(v.x[:137]*200000)).astype('i4');cd.prices(y,NB,idx,best);M=max(best);gap=q@y-6*M
   if gap>0:cache.append((y.copy(),M));prices[str(li)]=y.tolist();sol=True;break
   add=np.unique(idx[best>v.x[-1]*200000-5]);Aadd=get(add);AA=np.unique(np.r_[AA,Aadd],axis=0)
  print('six nonresponding original7D sheets',li,'closed',sol,'learned',len(prices),'active',len(AA),'iterations',t,flush=True);ysfile.write_text(json.dumps(prices,separators=(',',':')))
if __name__=='__main__':native(Path(sys.argv[1]),int(sys.argv[2]),sys.argv[3],len(sys.argv)>4)
