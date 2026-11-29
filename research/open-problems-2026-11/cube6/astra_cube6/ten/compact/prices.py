"""Produce (not trust) convex integer row-price cuts for fixed graph plus integer orbit-type counts.
Discovery is floating-point. Every accepted strict cut is evaluated afresh on actual binary columns with integer arithmetic.
"""
from pathlib import Path
import sys,os,argparse,itertools,json,warnings
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from collections import Counter
P=Path(__file__).resolve().parent;C=P.parent/'chain'
sys.path.insert(0,str(C));from symmetry_geometry import rawrows,SHAPES
warnings.filterwarnings('ignore',message='Unrecognized options detected')
I=tuple(range(7));V=np.array([v for v in range(1,128)if v.bit_count()<=3]);E=list(itertools.combinations(I,2));cards=np.array([int(v).bit_count()for v in V])
R=rawrows();A=np.array([[(r[-1]>>i)&1 for i in range(63)]for r in R],dtype=np.int32);ty=np.array([next(i for i,(_,s)in enumerate(SHAPES)if tuple(sorted(r[2:9]))==s)for r in R]);Q=np.array([[int(A[np.flatnonzero(ty==j)[0],cards==i].sum())for i in (1,2,3)]for j in range(11)])
assert np.array_equal(Q,np.array([[6,0,0],[5,5,0],[5,0,10],[4,8,4],[4,4,12],[3,9,12],[4,1,6],[4,0,8],[4,1,4],[3,4,7],[3,3,9]]))
ap=argparse.ArgumentParser();ap.add_argument('graphs',nargs='*',type=int);ap.add_argument('--edges',nargs='+',type=int,default=[10,11]);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--limit-graphs',type=int);ap.add_argument('--nomargin',action='store_true');op=ap.parse_args()
mtx={};base={}
def compositions(n,l):
 for sep in itertools.combinations(range(n+l-1),l-1):
  s=(-1,)+sep+(n+l-1,);yield tuple(s[i+1]-s[i]-1 for i in range(l))
def plans(p):
 if p in base:return base[p]
 a=[]
 for sp in [-1,6,7,8,9,10]:
  for v in compositions(25-p-(sp>=0),6):
   q=np.array(v+tuple(int(j==sp)for j in range(6,11)));ex=q@Q+np.array((2*p-70,10*p-210,20*p-350))
   if min(ex)<0 or not op.nomargin and (ex[0]>(sp<0) or ex[2]<5):continue
   a.append(q)
 base[p]=np.stack(a);return base[p]
def mat(ix):
 if ix in mtx:return mtx[ix]
 ci=np.flatnonzero(np.isin(ty,ix));B=np.zeros((len(ci),len(ix)),dtype=np.int8)
 for i,typ in enumerate(ix):B[ty[ci]==typ,i]=-1
 out=csc_matrix(np.hstack([A[ci],B]));mtx[ix]=(out,np.r_[np.ones(63),np.zeros(len(ix))][None,:]);return mtx[ix]
def price(y):
 z=A@y;return np.array([max(z[ty==j])for j in range(11)],dtype=np.int64)
def cfix(g,m,p,prev):
 H=np.stack([((V>>i)^(V>>j))&1 for j0,(i,j)in enumerate(E)if m>>j0&1]).sum(0)
 d=np.maximum(0,10-H).astype(int);qs=plans(p);live=set(range(len(qs)));cert=[];openq=[]
 # Existing row prices can be shared between graphs. No non-strict inequality is trusted.
 def use(y):
  z=price(y);gap=qs@z-int(d@y);cut=set(np.flatnonzero(gap<0))&live
  if cut:live.difference_update(cut);cert.append(list(map(int,y)))
  return len(cut)
 for y,z in prev:
  cut=set(np.flatnonzero(qs@z<int(d@y)))&live
  if cut:live.difference_update(cut);cert.append(list(map(int,y)))
 while live:
  j=min(live);q=qs[j];J=tuple(map(int,np.flatnonzero(q)));M,F=mat(J);z=linprog(np.r_[-d,q[list(J)]],A_ub=M,b_ub=np.zeros(M.shape[0]),A_eq=F,b_eq=[1],bounds=(0,None),method='highs',options={'threads':1})
  if z.status!=0:raise RuntimeError(z.message)
  if z.fun<-1e-9:
   for n in (10000,100000,1000000):
    y=np.maximum(0,np.rint(n*z.x[:63]).astype(np.int64));g0=np.gcd.reduce(y);y//=max(1,g0)
    if int(q@price(y))<int(d@y):
     use(y);prev.append((y,price(y)));break
   else:live.remove(j);openq.append(j)
  else:live.remove(j);openq.append(j)
 rec={'id':g,'mask':m,'edges':p,'count':len(qs),'prices':cert,'open_plans':openq,'nomargin':op.nomargin}
 print('graph',g,p,'integer type plans',len(qs),'exact negative',len(qs)-len(openq),'LP or unresolved',len(openq),'prices',len(cert),flush=True)
 return rec
if __name__=='__main__':
 rows=[]
 for line in (C/'six10.graphs').read_text().splitlines():
  g,m,p,_,_orb,*_=map(int,line.split())
  if p in op.edges and(not op.graphs or g in op.graphs):rows.append((g,m,p))
 if op.limit_graphs:rows=rows[:op.limit_graphs]
 prev=[];op.out.mkdir(exist_ok=True,parents=True)
 for g,m,p in rows:
  rec=cfix(g,m,p,prev);(op.out/f'g{g}.json').write_text(json.dumps(rec,separators=(',',':'))+'\n')
