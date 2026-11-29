"""Prepare eight-label integral incidence chains. A numerical weight is only a suggestion: every row written is a valid integer conic sum of elementary inequalities, every individual cap has an integer check."""
import os,sys,json
from pathlib import Path
import numpy as np
from itertools import combinations
from scipy.sparse import vstack
os.environ['SEVEN_TRIANGLE_ONLY']='1';os.environ['SEVEN_TRANSFER_G']='1';os.environ['SEVEN_NO_FOLD']='1'
def pkg(f,front,out,order=None,mode='full'):
 from seven19_warm_bounds import load
 j=np.load(f);typed='types'in j
 if typed:os.environ.pop('SEVEN_TRANSFER_G',None)
 else:os.environ['SEVEN_TRANSFER_G']='1'
 if typed:os.environ['SEVEN_TYPED_CG']='1'
 else:os.environ.pop('SEVEN_TYPED_CG',None)
 g,t,N,U,F,b0,B,b1,orb=load(f);A=vstack([F,B],format='csr');b=np.r_[b0,b1];E=list(combinations(range(8),2));eds=[e for i,e in enumerate(E)if g>>i&1];V=np.array(j['v']);bits=np.unpackbits(j['bits'],axis=1,bitorder='little')[:,1:];r=j['req'].astype(int);typed='types'in j
 def sym():
  for o in orb:
   if len(o)>1:U[list(o)]=min(U[i]for i in o)
 def replay(y,un):
  val=-A[un].T@y[un];bb=int(y@b);so=np.argsort(-val);ke=so[np.cumsum(U[so])-U[so]<t];vv=np.repeat(val[ke],U[ke])[:t];pre=np.r_[0,np.cumsum(vv)]
  if len(vv)<t or bb+pre[t]<0:return False
  for l in range(1,t+1):U[(U>=l)&(bb+l*val+pre[t-l]<0)]=l-1
  sym();return not(np.any((-A.minimum(0))@U<-b)or sum(U)<t)
 K=[];d=[];seen=set()
 def new(q,bt):
  q=np.asarray(q,dtype=np.int64);bt=int(bt);q=q-q.min()if False else q
  if abs(q).max(initial=0)>950000 or abs(bt)>10**7:return
  z=int(q.min());q=q-z;bt-=t*z
  if q.max()==q.min()or bt<=0:return
  # Every candidate q column coefficient is nonnegative after constant slot shift.
  key=q.tobytes()
  if key not in seen:K.append(q);d.append(bt);seen.add(key)
 fn=Path(front) if front else None
 if fn and fn.exists():
  if typed:pass
 if fn and fn.exists():
  w=json.loads(fn.read_text());assert list(N)==w['ids']
  for z in w['proof']:
   y=np.zeros(len(b),dtype=np.int64)
   for i,jj in z:assert jj>=0;y[i]=jj
   live=replay(y,np.flatnonzero(y));small=np.rint(y/y.max()*512).astype(int);nz=np.flatnonzero(small);new(-A[nz].T@small[nz],-b[nz]@small[nz])
   if not live:return False
 if not(np.any(U)):return False
 A0=bits[N].astype('int32');R=np.array(r);w=np.asarray(j['weights']);K0=len(K)
 # Native layer inequalities and radii about all seven contraction anchors
 Np=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);la=np.minimum(Np.sum(axis=1),8-Np.sum(axis=1)); full=np.ones(127,dtype=int)
 for y in w:
  if max(y)>0:
   y=np.rint(y/max(y)*400).astype(int);new(A0@y,int(R@y))
 for z in np.unique(R):
  if z==0:continue
  for lv in list(range(1,5))+[0]:
   y=(R>=z)&((la==lv)if lv else True);new(A0@np.int32(y),R@y)
 for e in eds:
  sc=(Np[:,e[0]]==Np[:,e[1]])
  for z in (0,3,5):
   y=sc&(R>=z);new(A0@np.int32(y),R@y)
 for st in ([range(0,len(b0))]if mode=='rows' or os.environ.get('SEVEN_CHAIN_RICH') else []):
  for i in st:new(-np.ravel(A[i].toarray()),-b[i])
 if order is None:
  degrees=[sum(i in e for e in eds)for i in range(8)];ls=sorted(range(8),key=lambda i:(-degrees[i],i));order=[ls[0]]
  while len(order)<8:
   on=[i for i in ls if i not in order];order.append(max(on,key=lambda i:(sum(tuple(sorted((i,k)))in eds for k in order[:2]),sum(tuple(sorted((i,k)))in eds for k in order),degrees[i])))
 else:order=list(map(int,order))
 if not typed:
  keys=sorted({(int(v[0]),*sorted(v[1:]))for v in V[N]});did={k:i for i,k in enumerate(keys)};q=[-1]*len(keys);T=np.array([did[(v[0],*sorted(v[1:]))]for v in V[N]])
 else:
  T=j['types'][N];q=list(map(int,j['quota']))
  for i,c in enumerate(q):
   on=T==i;new(on.astype(int),c);new(-on.astype(int),-c)
   if len({(int(v[0]),*sorted(v[1:]))for v in V[N[on]]})>1:q[i]=-1
  for z in j['force5'][N].T:new(z.astype(int),8-len(eds))
  for y,e in zip(range(1,5),j['excess']):
   l=(la==y);new(-A0@l.astype(int),-int(R@l)-int(e))
 if typed and os.environ.get('SEVEN_CHAIN_ACTUAL'):
  from seven19_double_fold import merged
  from itertools import product
  Q=V[N];cc=[]
  for a,b in eds:
   J=[i for i in range(8)if i not in(a,b)]
   merged1=np.c_[Q[:,np.array(J)+1],Q[:,a+1]+Q[:,b+1]]
   v=np.sort(merged1,axis=1);cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
  for e,f in combinations(eds,2):
   Vs=np.stack([Q[:,np.array(b)+1].sum(axis=1) for b in merged(e,f)],axis=1);v=np.sort(Vs,axis=1)
   cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
  H=np.stack(cc);dem=np.array([7-len(eds)]*len(eds)+[8-len(eds)]*(len(cc)-len(eds)))
  for a,c in zip(H,dem):new(a,c)
  # Equal quota makes these joint cuts stronger than a uniform bound for each column separately.
  orig=j['quota'];seq=np.array(list(product(range(3),repeat=len(cc))),dtype=int)if len(cc)<=6 else np.eye(len(cc),dtype=int)
  grp=[T==c for c in range(len(orig))]
  for a,bm in zip(seq@H,seq@dem):
   if any(not np.any(i&(U>0)) for i in grp):return False
   mt=np.array([int(a[i&(U>0)].max())for i in grp]);bg=sum(mt*orig)-bm
   if bg<0:return False
   fee=mt[T]-a;U=np.minimum(U,np.where(fee>0,int(bg)//np.maximum(1,fee),t))
  if any(not np.any(i&(U>0))for i in grp):return False
 il=np.flatnonzero(U>0)
 if typed and set(np.flatnonzero(q))-set(T[il]):return False
 wgt=np.stack(K,axis=1)if K else np.empty((len(N),0));loc=Path(out);loc.parent.mkdir(exist_ok=True,parents=True)
 with loc.open('w')as fd:
  print(g,t,len(il),len(K),len(q),file=fd);print(*order,file=fd);print(*R,file=fd);print(*d,file=fd);print(*q,file=fd)
  cols=j['bits'][N].view('<u8').reshape(-1,2)
  for a in il:
   lo,hi=map(int,cols[a]);bv=(lo|(hi<<64))>>1;assert int(bv.bit_count())==A0[a].sum()
   print(int(N[a]),U[a],T[a],*V[N[a]],bv%(1<<64),bv>>64,*wgt[a],file=fd)
 return True
if __name__=='__main__':
 done=pkg(sys.argv[1],sys.argv[2]if sys.argv[2]!='-'else None,sys.argv[3],sys.argv[4]if len(sys.argv)>4 else None);print('prepared'if done else'infeasible during exact ledger')
