"""Proof by integer price on all diagonal true-cut quotas. Native fixed graph (cost-filtered packs); compress row orbits of individual columns and point/quotient constraints only by adding. Does not assert an invariant completion. Exact upper cap per orbit and every recorded price rechecked after proposal."""
from pathlib import Path
from itertools import permutations,combinations
import numpy as np,sys,os,json,time
from seven19_allfold_features import FoldFeatures

class Geo:
 def __init__(self,f):
  from seven_pack_sat import charges
  J=np.load(f);g=int(Path(f).stem[1:]);self.t=t=int(J['remainder']);V=[tuple(map(int,a))for a in J['v']];A=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(np.int8);r=J['req'];w=J['weights'];win=A@w.T;M=win.max(axis=0);gap=t*M-r@w.T;assert min(gap)>=0;d=M-win;U=np.minimum(t,np.min(np.where(d>0,gap//np.maximum(d,1),t),axis=1));h=np.minimum(t,r+np.where(w.T>0,gap//np.maximum(1,w.T),t).min(axis=1));U=np.minimum(U,np.where(A,h,t-r).min(axis=1));E=[e for i,e in enumerate(combinations(range(8),2))if g>>i&1];aut=[p for p in permutations(range(8))if{tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];M={v:i for i,v in enumerate(V)};Q=[charges(v,E) for v in V];U[np.array(Q).max(axis=1)>1]=0;seen=set();R=[];inds=[];up=[];keep=[]
  for k,v in enumerate(V):
   if k in seen:continue
   O={M.get((v[0],*(v[i+1]for i in p)),-1)for p in aut};seen|=O
   if -1 in O or any(U[i]==0 for i in O):continue
   c=min(int(U[i])for i in O)*len(O);up.append(min(c,t));inds.append(sorted(O));R.append(k)
  O=[];seen=set()
  for s in range(1,128):
   if s in seen:continue
   o=sorted({min(v:=sum(1<<p[i]for i in range(8)if s>>i&1),255^v)for p in aut});seen.update(o);O.append(np.array(o)-1)
  a=A[R];P=np.stack([a[:,o].sum(axis=1)for o in O],axis=1);H=np.array([sum(h[o])for o in O]);L=np.array([sum(r[o])for o in O]);VQ=FoldFeatures(E,aut);Z=VQ.features(a);rhs=VQ.rhs;EC=[];left=set(E);Q=np.array(Q)[R]
  while left:
   e=min(left);o={tuple(sorted((p[e[0]],p[e[1]])))for p in aut};left-=o;ix=[E.index(q)for q in o];EC.append((-(Q[:,ix]>0).sum(axis=1),-2*len(o)))
  CL=np.empty((len(R),0));cr=[]
  if os.environ.get('SEVEN_CYCLE_CHORD'):
   from seven19_cycle_chord_features import CycleChords
   xx=CycleChords(g,aut);CL=xx.apply(np.array(V,dtype=np.int16)[R]);cr=xx.rhs
  if os.environ.get('SEVEN_EXACT_SIX'):
   from seven19_exact_six_features import ExactSix
   xx=ExactSix(g,aut);CL=np.concatenate([CL,xx.apply(np.array(V,dtype=np.int16)[R])],axis=1);cr=list(cr)+list(xx.rhs)
  F=np.c_[P,-P,*[v for v,b in EC],CL,Z].T.astype('int16');D=np.r_[L,-H,[b for v,b in EC],cr,rhs].astype('int32');# Higher/empty fold capacities have exactly same order in the independent verifier.
  # Use original linear capacities separately before rounding to an orbit. F shift yields bounded costs; store only tight, distinct rows.
  C={};st=len(L)*2+len(EC)
  for i,(v,b)in enumerate(zip(F,D)):
   if v.min()*t>=b:continue
   q=v.tobytes();a=C.get(q);C[q]=[int(b),i]if a is None or b>a[0]else a
  ix=[j for b,j in C.values()];self.F=F[ix];self.D=D[ix];self.ix=ix;self.up=np.array(up);self.start=[i for i,j in enumerate(ix)if j<st];self.ids=R;self.inds=inds;self.g=g
 def proof(self,y,U):
  F,D,t=self.F,self.D,self.t;si=np.flatnonzero(y);w=np.asarray(y[si]@F[si]);target=int(y@D);assert int(abs(y).sum())*max(10000,int(abs(D).max()))*t<2**62;o=np.argsort(-w);uu=U[o];sel=np.cumsum(uu)-uu<t;v=np.repeat(w[o][sel],uu[sel])[:t];pre=np.r_[0,np.cumsum(v)];
  if len(v)<t or target>pre[t]:return None
  V=U.copy()
  for j in range(1,t+1):V[(V>=j)&(j*w+pre[t-j]<target)]=j-1
  return V

def solve(f,out,sec=60):
 from scipy.optimize import linprog
 start=time.monotonic()
 if str(f).endswith('.geom.npz'):
  z=np.load(f);geo=Geo.__new__(Geo);geo.F=z['F'];geo.D=z['D'];geo.up=z['up'];geo.t=int(z['t']);geo.g=int(z['g']);geo.start=list(map(int,z['start']))
 else:geo=Geo(f)
 F,D,U,t=geo.F,geo.D,geo.up.copy(),geo.t;A=geo.start;on=set(A);Y=[];obj=None;ix=0;np.random.seed(66);order=np.random.permutation(len(U));g=geo.g;print(g,'orbit-geometry',F.shape,'live',len(U),'initial rows',len(on),flush=True)
 for it in range(10000):
  if time.monotonic()>start+sec:break
  # max separation feasibility, then lex local objectives; dual of a secondary LP converted to the same slot-cap relax exact.
  j=-1 if obj is None else obj;v=np.zeros(len(U)+1);v[-1]=1 if j<0 else 0
  if j>=0:v[j]=-1
  A=sorted(on);W=np.c_[-F[A].astype(float),-np.ones(len(A))];z=linprog(v,A_ub=W,b_ub=-D[A],A_eq=np.r_[np.ones(len(U)),0][None,:],b_eq=[t],bounds=[(0,int(u))for u in U]+[(0,None if j<0 else 0)],method='highs',options={'threads':1});
  if not z.success:obj=None;continue
  y=np.zeros(len(D),dtype=np.int64);y[A]=np.maximum(0,np.rint(-z.ineqlin.marginals*1000000.)).astype(np.int64);u=geo.proof(y,U)
  if u is None or np.any(u<U):
   Y.append([[int(k),int(y[k])]for k in np.flatnonzero(y)]);
   if u is None or u.sum()<t:print('closed',it,len(Y),flush=True);Path(out).write_text(json.dumps(dict(g=g,proof=Y,status='NO',features=F.shape),separators=(',',':')));return
   U=u;obj=None;continue
  x=z.x[:-1];si=np.flatnonzero(x>1e-10);viol=D-F[:,si]@x[si];bad=[k for k in np.flatnonzero(viol>1e-7)if k not in on];
  if bad:on.update(sorted(bad,key=lambda k:-viol[k])[:30]);obj=None;continue
  if z.x[-1]>1e-8:break
  while ix<len(order)and not U[order[ix]]:ix+=1
  if ix==len(order):break
  obj=order[ix];ix+=1
 print('open',g,it,'live',(U>0).sum(),'prices',len(Y),'head',len(on),flush=True);Path(out).write_text(json.dumps(dict(g=g,proof=Y,status='open'),separators=(',',':')))
if __name__=='__main__':
 if sys.argv[1]=='dump':
  g=Geo(sys.argv[2]);np.savez_compressed(sys.argv[3],F=g.F,D=g.D,up=g.up,t=g.t,g=g.g,start=g.start)
 else:solve(sys.argv[1],sys.argv[2],float(sys.argv[3]))
