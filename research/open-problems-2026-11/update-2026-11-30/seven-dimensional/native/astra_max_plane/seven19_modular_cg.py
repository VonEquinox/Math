"""Find and independently replay precise zero-half and prime-denominator Chvatal cuts for a fixed native graph/profile. All verification uses signed int64 with explicit size bounds. Tight rows, pivot order and floating-point LP only discover nonnegative multipliers. No constraint is trusted based on solver status."""
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import numpy as np,json,sys,time,warnings
warnings.filterwarnings('ignore')
class MCG:
 def __init__(self,j,k):
  self.j=j;self.k=k;e,pr=j['profiles'][k];self.pr=pr;self.Q=q=np.array([m for i,m in pr],dtype=np.int64);C=[j['options'][str(i)]for i,m in pr];self.sl=np.r_[0,np.cumsum([len(a)for a in C])];self.gg=gg=np.repeat(np.arange(len(q)),np.diff(self.sl));W=np.concatenate(C).astype(np.int16);self.F=(np.arange(len(q))[:,None]==gg).astype(np.int16);self.gg0=[np.where(gg==v)[0]for v in range(len(q))];dd=np.array(j['target'],dtype=int);p=len(j['layers']);A=np.c_[W,-W[:,:p]].T;d=np.r_[dd,-dd[:p]-np.array(e)[j['layers']]];U=q[gg].copy()
  for it in range(3):
   mx=np.stack([A[:,idx[U[idx]>0]].max(axis=1)for idx in self.gg0],axis=1);room=mx@q-d;assert min(room)>=0;V=U.copy()
   for mr,co,rem in zip(mx,A,room):
    z=mr[gg]-co;U=np.minimum(U,np.where(z>0,rem//np.maximum(1,z),200))
   if np.array_equal(V,U):break
  self.U=U;self.baseA=np.r_[A,self.F,-self.F].astype(np.int16);self.based=np.r_[d,q,-q].astype(np.int64);self.ab0=len(self.baseA);self.new=[];self.rd=[];self.cert=[];self.dup=set();self.rng=np.random.default_rng(714947+11*k)
 def mat(self):return (np.vstack([self.baseA,*self.new])if self.new else self.baseA,np.r_[self.based,self.rd].astype(np.int64))
 def cut(self,A,d,p,M,R):
  assert p>=2 and len(set(M))==len(M) and all(0<=v<len(self.gg)for v in M);ix,v=zip(*R);assert len(set(ix))==len(ix)and all(0<=i<len(A)and 0<b<p for i,b in R)
  co=np.array(v,dtype=np.int64)@A[list(ix)];rhs=int(np.array(v,dtype=np.int64)@d[list(ix)]);h=np.array(M,dtype=int);dv=rhs-int(co[h]@self.U[h]);co[h]*=-1;w=-((-co)//p);w[h]*=-1;dv=-((-dv)//p)+int(w[h]@self.U[h]);mn=np.array([w[idx].min()for idx in self.gg0]);w-=mn[self.gg];dv-=int(mn@self.Q)
  if dv<=0:return None,None
  w=np.minimum(w,dv);z=int(np.gcd.reduce(w))
  if z:w//=z;dv=(dv+z-1)//z
  assert max(abs(int(dv)),w.max(initial=0))<2**30
  return w,dv
 def add(self,T):
  A,d=self.mat();p,M,R=T;w,r=self.cut(A,d,p,M,R)
  if w is None or w.max()>127 or (w.tobytes(),r)in self.dup:return False
  self.dup.add((w.tobytes(),r));self.new.append(w.astype(np.int16));self.rd.append(r);self.cert.append(T);return True
 def exact(self,dr,sec):
  J=self.j;k=self.k;D=J['target']+self.rd;oo={};W=np.array(self.new,dtype=np.int16).T if self.new else None
  for a,(i,m)in enumerate(self.pr):oo[str(i)]=np.c_[J['options'][str(i)],W[self.sl[a]:self.sl[a+1]]]if self.new else J['options'][str(i)]
  j2={**J,'options':oo,'target':D,'profiles':[J['profiles'][k]]};rt=solve(j2,0,time.monotonic()+sec);print('integer solver',rt['st'],rt.get('nodes'),flush=True)
  if rt['st']=='NO':n=test(j2,0,rt['tree']);(dr/'proof.json').write_text(json.dumps(rt['tree'],separators=(',',':')));print('PASS',len(self.cert),'integer Chvatal cuts;',n,'independent integer price-tree nodes',flush=True)
 def combinations(self,A,d,x,p,trials=4):
  # Treat variables known exactly at either integral bound as zero in the chosen orientation.
  U=self.U;M=np.flatnonzero((x>U-x+1e-6)&(U>0));mx=np.minimum(x,U-x);h=M.tolist();red=d-A[:,M]@U[M] if len(M)else d.copy();tight=np.where(abs(A@x-d)<2e-7)[0];cand=[];allpos=np.where(mx>1e-7)[0];I=allpos[np.argsort(-mx[allpos])];mz=len(I);ret=0
  for fc in (1.,.85,.7,.5,.3):
   k=int(np.ceil(fc*mz));X=I[:k];R=(A[tight][:,X]%p);rhs=red[tight]%p;mask=((R!=0).any(axis=1))|(rhs!=0);TT=tight[mask];G=np.array(R[mask],dtype=np.uint8);T=np.c_[G,rhs[mask]].astype(np.int16);last=len(TT)
   if not last:continue
   if p==2:
    # Bit column k is the target residue. Eliminate variable columns (low bits) first.
    gg=[int.from_bytes(z.tobytes(),'little')for z in np.packbits(T,axis=1,bitorder='little')]
    for attempt in range(trials):
     basis={};order=self.rng.permutation(last)
     for ic in order:
      v=gg[ic];mz0=1<<int(ic)
      while v:
       bit=(v&-v).bit_length()-1
       if bit==k:
        ix=[j for j in range(last)if mz0>>j&1];r=[(int(TT[j]),1)for j in ix];w,z=self.cut(A,d,p,h,r)
        if w is not None and w.max()<=127 and (w.tobytes(),z)not in self.dup and z-w@x>1e-5:cand.append((float(z-w@x),[p,h,r]));ret+=1
        break
       if bit in basis:rr,bt=basis[bit];v^=rr;mz0^=bt
       else:basis[bit]=v,mz0;break
      if ret>=14:break
     if ret>=14:break
   else:
    # Dense modular rows are only as wide as the LP vertex support. Keep provenance in the working row.
    for attempt in range(max(1,trials//2)):
     basis={};order=self.rng.permutation(last)
     for ic in order:
      v=T[ic].copy();c=np.zeros(last,dtype=np.int16);c[ic]=1
      for bb in sorted(basis):
       if v[bb]:
        rv,rc=basis[bb];s=int(v[bb]);v=(v-s*rv)%p;c=(c-s*rc)%p
      jj=np.flatnonzero(v[:k])
      if len(jj):
       bb=int(jj[0]);u=pow(int(v[bb]),-1,p);basis[bb]=(v*u%p,c*u%p)
      elif v[k]:
       c=c*pow(int(v[k]),-1,p)%p;r=[(int(TT[j]),int(c[j]))for j in np.flatnonzero(c)];w,z=self.cut(A,d,p,h,r)
       if w is not None and w.max()<=127 and (w.tobytes(),z)not in self.dup and z-w@x>1e-5:cand.append((float(z-w@x),[p,h,r]));ret+=1
      if ret>=10:break
   if ret>=8:break
  return cand
 def search(self,dr,iters,sec):
  dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);file=dr/'cuts.json'
  if file.exists():
   for a in json.loads(file.read_text()):assert self.add(a)
  for it in range(iters):
   A,d=self.mat();fun=self.rng.random(A.shape[1]) if not it or it%3==1 else np.zeros(A.shape[1]);z=linprog(fun,A_ub=-csc_matrix(A),b_ub=-d,bounds=list(zip(np.zeros(len(self.U)),self.U)),method='highs',options={'threads':1,'presolve':True})
   print('relax',it,z.status,len(self.cert),flush=True)
   if z.status!=0:break
   cand=[]
   for p in (2,3,5,7):
    cand+=self.combinations(A,d,z.x,p,trials=3)
    if len(cand)>=12:break
   cand.sort(reverse=True,key=lambda t:t[0]);added=0
   for sc,t in cand[:20]:
    if self.add(t):added+=1
   print('proved new cuts',added,'best gap',cand[0][0]if cand else None,flush=True)
   if added:file.write_text(json.dumps(self.cert,separators=(',',':')))
   if not added and it>=2:break
  self.exact(dr,sec)
if __name__=='__main__':
 j,orig,dr,it,sec=sys.argv[1:];j=Path(j);i=json.loads((j.parent/'ids').read_text()).index(int(orig));MCG(get(j),i).search(dr,int(it),int(sec))
