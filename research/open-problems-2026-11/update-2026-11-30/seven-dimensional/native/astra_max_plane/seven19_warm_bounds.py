"""Joint native capacity via an LP proposer and exact integer slot pricing with all 4138 fold geometries. Empty branch counts only if its integer bound is replayed, never by solver status alone. Designed for fixed small packs."""
import os,sys,json,time,warnings
import numpy as np
from pathlib import Path
from collections import Counter
from itertools import combinations,permutations
from scipy.sparse import csc_matrix,csr_matrix,vstack,hstack
from scipy.optimize._highspy import _core as hp
from seven19_partition_constraints import constraints,E
if not os.environ.get('SEVEN_WEAK_SIX'):
 from seven_pack_sat import charges
warnings.filterwarnings('ignore');RNG=np.random.default_rng(19719)
def load(f):
 J=np.load(f);g=int(Path(f).stem[1:]);V=[tuple(map(int,z))for z in J['v']];A=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(np.int8);n=len(V);S=np.asarray(J['weights']);r=J['req'];t=int(J['remainder']);ed={e for i,e in enumerate(E)if (g>>i)&1};H=np.zeros((n,len(ed)),dtype=np.int8) if os.environ.get('SEVEN_WEAK_SIX') else np.array([charges(v,sorted(ed))for v in V],dtype=np.int8);C=A@S.T;M=C.max(axis=0);D=t*M-r@S.T;assert min(D,default=0)>=0
 U=np.min(np.where((df:=M-C)>0,D//np.maximum(1,df),t),axis=1);U[H.max(axis=1)==2]=0;hi=np.minimum(t,r+np.where(S.T>0,D//np.maximum(1,S.T),t).min(axis=1));lo=r.copy()
 if 'excess'in J:
  ly=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);hi=np.minimum(hi,r+J['excess'][ly]);U=np.minimum(U,J['quota'][J['types']])
 U=np.minimum(U,np.where(A,hi,t-lo).min(axis=1));rows=[];rhs=[]
 def add(x,b):rows.append(np.asarray(x,dtype=np.int8));rhs.append(int(b))
 for h,l,b in zip(A.T,lo,hi):
  if l>0:add(-h,-l)
  if b<t:add(h,b)
 for h in H.T:add(h>0,2)
 if 'types'in J:
  for j,nj in enumerate(J['quota']):k=(J['types']==j).astype(np.int8);add(k,nj);add(-k,-nj)
  for q in J['force5'].T:add(-q,len(ed)-8)
 # Empty restricted cuts apply to every true maximized row, as formal contraction count. Includes proper non-maximal wedges.
 rem,pr,ph=(np.zeros(n,dtype=bool),[],[]) if os.environ.get('SEVEN_NO_FOLD') else constraints(g,J['bits'],t,U);U[rem]=0;qsets=set()
 if 'types'in J and os.environ.get('SEVEN_TYPED_CG'):
  from seven19_typed_cg import build
  cg,cb=build(J['bits'],J['types'],J['quota'],r,J['excess']);pr+=cg;ph+=cb
 if os.environ.get('SEVEN_TRANSFER_G'):
  from seven19_graph_transfer import graph_capacity
  non,prow,phi=graph_capacity(g,V,t);U[non]=0
  for rr,hh in zip(prow,phi):add(rr,hh)
 for j,dj in enumerate(D):
  d=df[:,j]
  for i in range(1,t):
   q=(i+1)*d>dj;key=(i,np.packbits(q).tobytes())
   if sum(q)>i and key not in qsets:qsets.add(key);add(q,i)
 if os.environ.get('SEVEN_NEW_QUOTIENT'):
  from seven19_quotient_cut_prices import quota_rows
  xx,xb=quota_rows(g,J['bits'],t,U);pr+=xx;ph+=xb
 G=[p for p in permutations(range(8))if {tuple(sorted((p[a],p[b])))for a,b in ed}==ed];vi={v:i for i,v in enumerate(V)}
 # A valid solution and all graph relabelings survive, not necessarily individually symmetric.
 U=np.array([min(U[vi[w]] if w in vi else 0 for w in ((v[0],)+tuple(v[j+1]for j in p)for p in G))for v in V]);N=np.flatnonzero(U);inv={int(i):j for j,i in enumerate(N)};orbits={tuple(sorted({inv[vi[(V[i][0],)+tuple(V[i][j+1]for j in perm)]] for perm in G}))for i in N};F=csr_matrix(np.array(rows,dtype=np.int8)[:,N]);B=csr_matrix(np.array(pr,dtype=np.int8)[:,N]) if pr else csr_matrix((0,len(N)),dtype=np.int8);hh=np.array(ph);rr=np.array(rhs);U=U[N];keep=(B.maximum(0)@U>hh);return g,t,N,U,F,rr,B[keep],hh[keep],sorted(orbits)
def make(t,U,A,b):
 m,n=A.shape;one=np.ones(n);B=hstack([A,np.full((m,1),-1.)],format='csr');F=vstack([B,np.r_[one,0]],format='csc');H=hp._Highs();H.setOptionValue('output_flag',False);H.setOptionValue('threads',1);H.setOptionValue('solver','simplex');H.setOptionValue('presolve','off');lp=hp.HighsLp();lp.num_col_=n+1;lp.num_row_=m+1;lp.col_cost_=np.r_[np.zeros(n),1.];lp.col_lower_=np.zeros(n+1);lp.col_upper_=np.r_[U,np.inf];lp.row_lower_=np.r_[np.full(m,-np.inf),t];lp.row_upper_=np.r_[b,t];lp.a_matrix_.format_=hp.MatrixFormat.kColwise;lp.a_matrix_.start_=F.indptr;lp.a_matrix_.index_=F.indices;lp.a_matrix_.value_=F.data.astype(float);H.passModel(lp);return H
def review(h,B,b,U,t,proof):
 assert B.shape[1]==len(U);minU=U.copy();changed=0
 for scale in (1000000,100000000):
  y=np.maximum(0,np.rint(h*scale)).astype('int64');support=np.flatnonzero(y);v=-np.asarray(B[support].T@y[support]).ravel();z=int(y@b);assert (int(np.max(np.abs(y),initial=0))*len(b)+1)*(t+1)<2**61
  o=np.argsort(-v);take=o[np.cumsum(U[o])-U[o]<t];vals=np.repeat(v[take],U[take])[:t];pref=np.r_[0,np.cumsum(vals)]; 
  if len(vals)<t or z+pref[t]<0:
   proof.append([[int(j),int(y[j])]for j in support]);return None
  # Forcing l slots of j, then choosing best t-l independent of omitted forced slots RELAXES: strictly negative rules out all >=l (there are integer slots left).
  for l in range(1,t+1):
   bad=(minU>=l)&(z+l*v+pref[t-l]<0)
   if np.any(bad):minU[bad]=l-1
  if not np.array_equal(U,minU):proof.append([[int(j),int(y[j])]for j in support]);return minU
 return minU
def run(f,maxsec,out):
 t0=time.perf_counter();g,t,N,U,F,r,B,h,orbits=load(f);n=len(U);nf=F.shape[0];A=vstack([F,B],format='csr');b=np.r_[r,h];nrow=A.shape[0];on=list(range(nf));inc=np.zeros(nrow,dtype=bool);inc[:nf]=True;pr=[];queries=0
 def sym(uu):
  for o in orbits:
   if len(o)>1:
    m=min(uu[i]for i in o);uu[list(o)]=m
  return uu
 def end(st):
  Path(out).mkdir(exist_ok=True,parents=True);fn=Path(out)/f'g{g}.json';fn.write_text(json.dumps(dict(g=g,ids=N.tolist(),q=queries,added=np.flatnonzero(inc).tolist(),initial=n,live=int((U>0).sum()),st=st,proof=pr),separators=(',',':'))+'\n');print(g,st,'from',n,'live',int((U>0).sum()),'q',queries,'usedrow',int(inc.sum()),'time',round(time.perf_counter()-t0,2),flush=True);return st
 def integer_fails():
  return int(sum(U))<t or np.any((-A.minimum(0))@U < -b)
 def price(s,H,ids):
  y=np.zeros(len(b));y[ids]=np.maximum(0,-np.array(s.row_dual)[:-1]);z=review(y,A,b,U,t,pr);return None if z is None else sym(z)
 def sep(x):
  d=A@x-b;e=np.flatnonzero((d>2e-7)&(~inc))
  if len(e)>28:e=e[np.argsort(-d[e])[:28]]
  return e
 initial=os.environ.get('SEVEN_INIT_SAVED')
 if initial and (qf:=Path(initial)/(Path(f).stem+'.json')).exists():
  old=json.loads(qf.read_text());assert list(N)==old['ids']
  for yy in old['proof']:
   y=np.zeros(len(b),dtype=np.int64)
   for j,a in yy:y[j]=a
   v=-np.asarray(A.T@y).ravel();hb=int(y@b);o=np.argsort(-v);ii=o[np.cumsum(U[o])-U[o]<t];vals=np.repeat(v[ii],U[ii])[:t];p0=np.r_[0,np.cumsum(vals)];pr.append(yy)
   if len(vals)<t or hb+p0[t]<0:return end('NO')
   for l in range(1,t+1):U[(U>=l)&(hb+l*v+p0[t-l]<0)]=l-1
   U=sym(U)
   if integer_fails():return end('NO')
 done=set();last_i=-1;rounds=0
 while time.perf_counter()-t0<maxsec:
  if integer_fails():return end('NO')
  ids=np.flatnonzero(inc);M=make(t,U,A[ids],b[ids]);M.run();queries+=1
  if M.getModelStatus()!=hp.HighsModelStatus.kOptimal:return end('unknown')
  s=M.getSolution();x=np.array(s.col_value);uu=price(s,M,ids)
  if uu is None:return end('NO')
  if not np.array_equal(U,uu):U=uu;done.clear();continue
  if x[-1]>1e-6:return end('unknown')
  choose=sep(x[:-1])
  if len(choose):inc[choose]=True;continue
  M.changeColCost(n,0);M.changeColBounds(n,0,0);ii=[i for i in RNG.permutation(n)if U[i]>0 and i not in done];re=False;old=-1;cycle=0
  for i in ii:
   if time.perf_counter()-t0>=maxsec:break
   if old>=0:M.changeColCost(old,0.)
   M.changeColCost(int(i),-1.);old=int(i);M.run();queries+=1
   if M.getModelStatus()!=hp.HighsModelStatus.kOptimal:re=True;break
   s=M.getSolution();x=np.array(s.col_value);new=sep(x[:-1])
   if len(new):inc[new]=True;re=True;break
   uu=price(s,M,ids)
   if uu is None:return end('NO')
   if not np.array_equal(U,uu):
    cs=np.flatnonzero(U!=uu)
    for j in cs:M.changeColBounds(int(j),0.,float(uu[j]))
    U=uu;cycle+=len(cs);done.clear()
    if integer_fails():return end('NO')
    if cycle>max(15,n//12):re=True;break
   done.add(i)
  if re:continue
  if not len(ii) or time.perf_counter()-t0>=maxsec:break
 return end('open')
if __name__=='__main__':
 folder,out,sec=sys.argv[1:4];fs=sorted(Path(folder).glob('*.npz'),key=lambda p:len(np.load(p)['v']))
 for f in fs:
  if not (Path(out)/(f.stem+'.json')).exists():run(f,float(sec),out)
