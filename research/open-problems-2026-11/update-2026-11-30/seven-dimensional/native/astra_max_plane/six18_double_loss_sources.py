"""Complete four-dimensional 15-row models as inputs for 6D two-fold uplift. Return actual 15-row labelled sets (not relaxed maximal traces) and raw seven-label source rows for the 223559 maximal hyperplanes."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
import numpy as np,sys,json
def temps(f):
 from four15_real_templates import run,E,V,C
 mp=[]
 for p in permutations(range(5)):
  a=[]
  for x in range(16):
   w=sum(1<<p[i]for i in range(5)if x>>i&1);a.append(min(w,31^w))
  mp.append(a)
 rows=set();L=json.load(open(f));d2=[((2,)+(1,)*9,10,run())]
 for g,n,B in L+d2:
  C0=[m for m,c in zip(C,g)for i in range(c)]
  for r in B:
   for point in mp:
    X=tuple(sorted(sum(1<<point[x]for x in V if m>>x&1)for m in C0+list(r)));assert len(X)==15;rows.add(X)
 assert len(rows)==1004;return sorted(rows)
def native(ty):
 P=Path(__file__).resolve().parent;D=[];V=[]
 for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines():
  d,_,*a=map(int,l.split());A=np.array(sorted(set(permutations(a))),dtype=np.int16);D.append(np.full(len(A),d,dtype=np.int16));V.append(A)
 D=np.concatenate(D);V=np.vstack(V);assert len(V)==223559;X=((np.arange(64)[:,None]>>np.arange(7))&1).T.astype(np.int16,copy=False);W=np.packbits(V@X==D[:,None],axis=1,bitorder='little').copy().view('<u8').ravel()
 E=[(0,1),(2,3)if ty=='M'else(1,2)];blocks=[(0,1),(2,3),(4,),(5,),(6,)]if ty=='M'else[(0,1,2),(3,),(4,),(5,),(6,)];Dg=[sum(1<<i for j,B in enumerate(blocks)if s>>j&1 for i in B)for s in range(16)];pat=np.zeros(len(V),dtype=np.int32)
 for j,s in enumerate(Dg[1:]):pat|=(((W>>s)&1).astype(np.int32)<<(j+1))
 T=[(V==0).sum(axis=1)==5];filt=np.ones(len(V),dtype=bool)
 for i,j in E:
  v=V[:,i]+V[:,j];p=np.delete(V,(i,j),axis=1);T.append(((v==0)+(p==0).sum(axis=1)==4)&((v==D)+(p==D[:,None]).sum(axis=1)==2));z=np.uint64(sum(1<<s for s in range(64)if ((s>>i^s>>j)&1)==0));filt&=(W&z)!=0
 if ty!='M':
  z=np.uint64(sum(1<<s for s in range(64)if ((s^s>>2)&1)==0));filt&=(W&z)!=0
 return W[filt],pat[filt],np.stack(T,axis=1)[filt],E,np.uint64(sum(1<<int(s)for s in Dg))
if __name__=='__main__':
 print('4D true templates',len(temps(sys.argv[1])),flush=True)
 for ty in ['M','A']:
  W,P,T,E,g=native(ty);print(ty,len(W),len(set(P)),'empty',int((P==0).sum()),flush=True)
