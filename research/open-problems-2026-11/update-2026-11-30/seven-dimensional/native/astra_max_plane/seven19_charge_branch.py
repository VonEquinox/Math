"""Exact integer disjunctions on pooled counts, not only on an individual oriented plane. Farkas leaves recomputed as integer capped knapsacks in each fixed signature. Fractional relaxations are used exclusively to find and order potential cuts."""
from pathlib import Path
from scipy.optimize._highspy import _core as hp
from scipy.sparse import csc_matrix,vstack,hstack
import numpy as np,json,sys,time,os
from seven19_modular_cg import MCG
from seven19_bulk_orbit_prices import get
class Charge:
 def __init__(self,m,mode=0):
  self.m=m;self.q=m.Q;self.gg=m.gg;self.ix=m.gg0;self.U=m.U;self.mode=mode;A,d=m.mat();ll=len(m.based)-2*len(m.Q);A=np.r_[A[:ll],A[len(m.based):]];d=np.r_[d[:ll],d[len(m.based):]];self.n=A.shape[1];keep=self.U>0;self.live=np.where(keep)[0];self.rev=np.full(self.n,-1);self.rev[self.live]=np.arange(len(self.live));self.X=A;self.d=d;self.p=len(d);self.nat=np.concatenate([m.j['options'][str(i)][:,:127]for i,k in m.pr]);self.rs=[];self.dim=[];self.dup={};self.lo=[];self.hi=[];self.score0=[];self.incB=[]
  def add(z,prio):
   z=np.array(z,dtype=np.int16);z[~keep]=0
   # Normalize a pooled integer count by its constant group contributions and greatest common divisor.
   mn=np.array([z[idx[keep[idx]]].min()for idx in self.ix]);z-=mn[self.gg];z[~keep]=0;h=int(np.gcd.reduce(z[keep]))
   if not h:return
   z//=h
   hi=int(sum(self.q[g]*z[idx].max()for g,idx in enumerate(self.ix)));nz=int(np.count_nonzero(z))
   if hi==0:return
   ky=z.tobytes()
   if ky in self.dup:
    u=self.dup[ky];self.score0[u]=max(self.score0[u],prio);return
   i=len(self.rs);self.dup[ky]=i;self.rs.append(z);self.lo.append(0);self.hi.append(hi);self.score0.append(prio)
  for j,row in enumerate(A[:ll]):
   if j>=127 and j<m.j['target'].__len__():add(row,1.6)
  for i,(ty,q0)in enumerate(m.pr):
   T=(self.gg==i);x=self.nat;mul=2.7 if q0<=2 else 1.5
   for j in range(127):add(T*x[:,j],mul)
   if ty==1128:
    pos=np.stack([x[:,(1<<s)-1]if s<7 else x[:,126]for s in range(8)],axis=1)
    # Original folded subsets use min(v,255^v). The all-seven singleton is index126.
    def hit_idx(bits):return min(bits,255^bits)-1
    neg=np.zeros_like(pos)
    for s in range(8):
     # Opposite the zero labels: with any positive companion, b_negative+b_positive=0 never 1.
     notzero=np.sum(np.stack([x[:,hit_idx((1<<s)|(1<<j))]*pos[:,j] for j in range(8)if s!=j]),axis=0)==0;neg[:,s]=notzero&(pos[:,s]==0)
    assert np.all(neg[T].sum(axis=1)==1)
    supp=neg+pos
    for s in range(8):
     add(T*neg[:,s],3.6);add(T*supp[:,s],2.2)
     for j in range(s):
      add(T*supp[:,s]*supp[:,j],2.4);add(T*pos[:,s]*pos[:,j],2.7)
  for j in self.live:
   z=np.zeros(self.n,dtype=np.int16);z[j]=1;add(z,.75)
  self.K=np.stack(self.rs);self.lo=np.array(self.lo,dtype=int);self.hi=np.array(self.hi,dtype=int);self.score0=np.array(self.score0);self.ix=[np.where(self.gg[self.live]==g)[0]for g in range(len(self.q))];self.Uv=self.U[self.live]
 def prep(self):
  aa=self.X[:,self.live];d=self.d
  # Keep the strongest inequality for identical per-type normalized rows; remove always-satisfied inequalities.
  mn=np.stack([aa[:,idx].min(axis=1)for idx in self.ix],axis=1);dic={}
  for i in np.where(mn@self.q<d)[0]:
   co=aa[i]-mn[i,self.gg[self.live]];key=co.tobytes();r=int(d[i]-mn[i]@self.q);old=dic.get(key)
   if not old or r>old[0]:dic[key]=(r,int(i))
  base=sorted(i for r,i in dic.values());self.base=np.array(base);B=self.K[:,self.live];self.liveB=B;nb=len(base);nm=len(self.K);self.nm=nm;F=csc_matrix(self.m.F[:,self.live],dtype=float);n=B.shape[1]
  mat=hstack([vstack([csc_matrix(aa[base],dtype=float),csc_matrix(B,dtype=float),csc_matrix(-B,dtype=float),F],format='csc'),csc_matrix(np.r_[np.ones(nb+2*nm),np.zeros(len(self.q))][:,None])],format='csc')
  s=hp._Highs();s.setOptionValue('output_flag',False);s.setOptionValue('threads',1);s.setOptionValue('presolve','off');s.setOptionValue('solver','simplex');lp=hp.HighsLp();lp.num_col_=n+1;lp.num_row_=mat.shape[0];lp.col_cost_=np.r_[np.zeros(n),1.];lp.col_lower_=np.zeros(n+1);lp.col_upper_=np.r_[self.Uv,np.inf];lp.row_lower_=np.r_[d[base],np.full(2*nm,-np.inf),self.q];lp.row_upper_=np.r_[np.full(nb+2*nm,np.inf),self.q];lp.a_matrix_.format_=hp.MatrixFormat.kColwise;lp.a_matrix_.start_=mat.indptr;lp.a_matrix_.index_=mat.indices;lp.a_matrix_.value_=mat.data;s.passModel(lp);self.s=s;self.nb=nb;self.lammap=np.r_[self.base,self.p+np.arange(2*nm)];self.lv=self.lo.copy();self.uv=self.hi.copy()
 def candidate_price(self,src):
  c=np.zeros(self.n,dtype=np.int64);rhs=0
  for j,z in src:
   assert z>=0
   if j<self.p:c+=self.X[j].astype(np.int64)*z;rhs+=int(self.d[j])*z
   else:
    t=j-self.p
    if t<self.nm:c+=self.K[t].astype(np.int64)*z;rhs+=int(self.lv[t])*z
    else:t-=self.nm;c-=self.K[t].astype(np.int64)*z;rhs-=int(self.uv[t])*z
  assert max(max(abs(c).tolist())*sum(self.q),abs(rhs))<2**60;b=c[self.live];mx=0
  for g,idx in enumerate(self.ix):
   order=idx[np.argsort(-b[idx])];u=self.Uv[order];q=int(self.q[g]);vv=np.minimum(u,np.maximum(0,q-np.cumsum(u)+u));mx+=int(vv@b[order])
  return mx<rhs
 def search(self,sec,cap,log):
  self.prep();st=time.monotonic();dline=st+sec;self.nodes=0;self.positive=None;freq=np.zeros(len(self.K));siblings={};s=self.s;K=self.liveB;F=self.m.F[:,self.live];upper=self.hi;nb=self.nb;n=len(K)
  def rec():
   self.nodes+=1
   if self.nodes>cap or time.monotonic()>dline:return None
   s.run()
   if s.getModelStatus()!=hp.HighsModelStatus.kOptimal:return None
   v=s.getSolution();x=np.array(v.col_value);dual=np.array(v.row_dual)[:len(self.lammap)]
   if x[-1]>1.e-7:
    for scale in (1000,100000,10000000,100000000):
     wr=np.maximum(0,np.rint(dual*scale)).astype(np.int64);pack=[[int(self.lammap[i]),int(wr[i])]for i in np.flatnonzero(wr)]
     if self.candidate_price(pack):return ['p',pack]
    return None
   x=x[:-1];fv=K@x;fr=np.abs(fv-np.rint(fv));xt=np.rint(x).astype(int)
   if np.max(abs(x-xt))<1e-7:
    q=np.zeros(self.n,dtype=int);q[self.live]=xt;assert np.all(self.X@q>=self.d)and np.array_equal(self.m.F@q,self.q);self.positive=q;return ['true']
   low=np.floor(fv).astype(int);ok=(fr>1e-6)&(self.lv<=low)&(self.uv>low);assert np.any(ok)
   # Prefer a branch on an integer tagged subfamily at a balanced fractional value. Nontrivial filters on the few exceptional planes precede individual x_j unless a baseline/upper hit is tight.
   pr=self.score0.copy()
   if self.mode==1:pr=np.where((self.hi==1)&(pr>2),5.,pr)
   score=fr*pr*(1.+np.minimum(.8,.07*freq))/(1.+.04*np.minimum(10,self.uv-self.lv));score[~ok]=-1;t=int(np.argmax(score));a=int(low[t]);ol,ou=self.lv[t],self.uv[t];freq[t]+=.1
   self.uv[t]=a;s.changeRowBounds(nb+n+t,float(-a),np.inf);left=rec();self.uv[t]=ou;s.changeRowBounds(nb+n+t,float(-ou)if ou<upper[t]else -np.inf,np.inf)
   if self.positive is not None:return ['true']
   if left is None:return None
   self.lv[t]=a+1;s.changeRowBounds(nb+t,float(a+1),np.inf);right=rec();self.lv[t]=ol;s.changeRowBounds(nb+t,float(ol)if ol>0 else -np.inf,np.inf)
   if self.positive is not None:return ['true']
   if right is None:return None
   return ['b',t,a,left,right]
  r=rec();print('pooled integer branch',self.nodes,'rows',len(self.K),'status',('native-yes'if self.positive is not None else 'NO'if r else 'open'),round(time.monotonic()-st,2),flush=True)
  if r and self.positive is None:
   assert self.verify(r)==self.nodes;Path(log).write_text(json.dumps(r,separators=(',',':')));print('PASS integer branch replay',self.nodes,flush=True)
  if self.positive is not None:Path(str(log)+'.yes').write_text(json.dumps(self.positive.tolist()))
 def verify(self,tr):
  if tr[0]=='p':assert self.candidate_price(tr[1]);return 1
  _,t,a,l,r=tr;lo,hi=self.lv[t],self.uv[t];assert lo<=a<hi;self.uv[t]=a;u=self.verify(l);self.uv[t]=hi;self.lv[t]=a+1;v=self.verify(r);self.lv[t]=lo;return 1+u+v
if __name__=='__main__':
 f,orig,td,sec,mode=sys.argv[1:];f=Path(f);k=json.loads((f.parent/'ids').read_text()).index(int(orig));m=MCG(get(f),k);td=Path(td)
 if os.environ.get('SEVEN_BRANCH_CG') and (td/'cuts.json').exists():
  for x in json.loads((td/'cuts.json').read_text()):assert m.add(x)
 ch=Charge(m,int(mode));ch.search(float(sec),1000000,td/'pooled.json')
