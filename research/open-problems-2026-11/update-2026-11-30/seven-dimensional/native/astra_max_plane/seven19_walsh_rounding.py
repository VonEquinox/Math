"""Exact profile-sensitive integer hull cuts. Fourier wavelengths of order four expose the common denominator 48 of the (-1,1,1,1)-face. Rounding offsets depend on the known multiplicity of each type, not on an unproved choice of its labelled representatives. The underlying lower bounds follow solely from native point surplus in four known layers."""
from pathlib import Path
import numpy as np,json,sys,itertools,gzip
from functools import cache
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
import time,os
Q=list(itertools.combinations(range(8),4));N=np.arange(1,128);LY=np.array([min(int(s).bit_count(),8-int(s).bit_count())-1 for s in N]);Ch=np.array([[1-2*((int(s)&sum(1<<i for i in q)).bit_count()%2)for q in Q]for s in N],dtype=np.int16)
def ce(x):return -((-x)//48)
class CG:
 def __init__(self,J,k):
  e,pr=J['profiles'][k];self.J=J;self.k=k;self.e=np.array(e);self.Q=np.array([v for i,v in pr]);self.typ=[i for i,v in pr];self.O=[np.array(J['options'][str(i)],dtype=np.int8)for i,v in pr];self.fq=[a[:,:127].astype(np.int16)@Ch for a in self.O];self.slices=np.r_[0,np.cumsum([len(a)for a in self.O])];self.native=[a[:,:127]for a in self.O];assert len(J['layers'])==127 and J['point_groups']==[[i]for i in range(1,128)];self.base=np.array(J['target'][:127]);self.log=[];self.S={}
  assert np.all(self.fq[self.typ.index(1128)]%48==0) and np.all((self.fq[self.typ.index(1128)]==-48).sum(axis=1)==1)
 def matrices(self):
  d=np.array(self.J['target'],dtype=int);E=self.e;pr=self.J['profiles'][self.k][1];X=np.concatenate(self.O);A=np.c_[X,-X[:,:127]].T;b=np.r_[d,-d[:127]-E[LY]];groups=np.concatenate([np.full(len(a),i)for i,a in enumerate(self.O)]);f=np.arange(len(self.Q))[:,None]==groups
  if self.log:
   V=[];z=[]
   for fam,bb in self.log:
    aa,r=self.cut(fam,bb);V.append(np.concatenate(aa));z.append(r)
   return np.r_[A,V],np.r_[b,z],f
  return A,b,f
 def form(self,fam):
  w=np.zeros(70,dtype=np.int16)
  for h in fam:w[abs(h)-1]+=1 if h>0 else -1
  phi=Ch@w;d=int(self.base@phi+sum(E*int(phi[LY==l].min())for l,E in enumerate(self.e)));vals=[z@w for z in self.fq];return d,vals
 def cut(self,fam,b):
  d,vals=self.form(fam);b=np.array(b);return [ce(v+bb)for v,bb in zip(vals,b)],int(ce(d+b@self.Q))
 def familie(self,x,it,mode):
  N=70;L={(i,)for i in range(1,71)};fits=np.zeros(70);qi=self.typ.index(1128);xb=x[self.slices[qi]:self.slices[qi+1]];fits=-(xb@self.fq[qi])/48
  for q,a in enumerate(Q):
   cc=Q.index(tuple(j for j in range(8)if j not in a));L.add(tuple(sorted((q+1,cc+1))))
  for n in (1,2,3):
   for block in itertools.combinations(range(8),n):L.add(tuple(j+1 for j,b in enumerate(Q)if set(block)<=set(b)))
  top=np.argsort(-np.abs(fits-np.rint(fits)))[:min(22,sum(np.abs(fits-np.rint(fits))>1e-7))]+1
  for i,j in itertools.combinations(sorted(map(int,top)),2):L.add((i,j));L.add((i,-j))
  if mode>=1:
   rng=np.random.default_rng(3931+it*13)
   for h in range(250):
    nn=int(rng.integers(3,9));pool=top if len(top)>=nn and rng.integers(2) else np.arange(1,71);a=rng.choice(pool,size=nn,replace=False);a.sort();L.add(tuple((a*np.r_[1,rng.choice((-1,1),nn-1)]).tolist()))
  return L
 def find(self,x,it,maxcuts=15,mode=0):
  cand=[];xx=[x[a:b]for a,b in zip(self.slices,self.slices[1:])];fam=self.familie(x,it,mode)
  for ff in fam:
   d0,V=self.form(ff)
   for sg in (1,-1):
    f=tuple(sg*h for h in ff);d,vals=(d0,V)if sg==1 else self.form(f)
    # Threshold b=-v mod 48 is last before the next jump. Search all relevant thresholds and 47; type 1128 can use only offset zero since every coefficient is divisible by 48.
    bs=[];bsum=[]
    for i,(v,t)in enumerate(zip(vals,xx)):
     if self.typ[i]==1128:bs.append(np.array([0]));bsum.append(np.array([t@ce(v)]));continue
     bs0=np.unique(np.r_[(-np.unique(v))%48,47]);bsv=[];Av=[]
     for b in bs0:bsv.append(int(b));Av.append(float(t@ce(v+b)))
     bs.append(np.array(bsv));bsum.append(np.array(Av))
    shape=tuple(len(a)for a in bs);db=np.zeros(shape,dtype=np.int32)+d;ww=np.zeros(shape)
    for i,(bs0,v0,q)in enumerate(zip(bs,bsum,self.Q)):
     sh=tuple(len(bs0)if l==i else 1 for l in range(len(bs)));db+=q*bs0.reshape(sh);ww+=v0.reshape(sh)
    gain=ce(db)-ww;ix=np.unravel_index(np.argmax(gain),shape)
    if gain[ix]>1.e-6:
     b=tuple(int(v[j])for v,j in zip(bs,ix))
     if (f,b)not in self.S:cand.append((float(gain[ix]),f,b))
  cand.sort(reverse=True)
  for gap,f,b in cand[:maxcuts]:self.S[f,b]=1;self.log.append((f,b))
  return cand[:maxcuts]
 def copyaug(self):
  J=self.J;D=J['target'][:];ob={str(i):self.O[j]for j,i in enumerate(self.typ)};new=[[]for _ in self.typ]
  for f,b in self.log:
   aa,z=self.cut(f,b);D.append(z)
   for v,w in zip(new,aa):v.append(w)
  for i,v in zip(self.typ,new):
   if v:
    w=np.stack(v,axis=1);assert w.max()<128 and w.min()>-128;ob[str(i)]=np.c_[ob[str(i)],w.astype(np.int8)]
  return {**J,'target':D,'profiles':[J['profiles'][self.k]],'options':ob}
 def search(self,dr,its,sec):
  maxn=35;dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);lr=dr/'cuts.json'
  if lr.exists():
   self.log=[(tuple(f),tuple(b))for f,b in json.loads(lr.read_text())];self.S=dict.fromkeys(self.log,1)
  for it in range(its):
   A,d,F=self.matrices();z=linprog(np.zeros(A.shape[1]),A_ub=-csc_matrix(A),b_ub=-d,A_eq=csc_matrix(F.astype(float)),b_eq=self.Q,bounds=(0,None),method='highs');print('LP',it,'rows',A.shape[0],z.status,flush=True)
   if z.status==2:break
   if not z.success:break
   c=self.find(z.x,it,maxn,1 if it>=2 else 0);print('separate',len(c),c[0][0]if c else None,flush=True)
   if not c:break
   lr.write_text(json.dumps(self.log,separators=(',',':')))
  A=self.copyaug();ret=solve(A,0,time.monotonic()+sec);print('exact',ret['st'],ret.get('nodes'),flush=True)
  if ret['st']=='NO':
   rt=ret['tree'];print('direct integer verifier',test(A,0,rt),flush=True);(dr/'proof.json').write_text(json.dumps(rt,separators=(',',':')))
if __name__=='__main__':
 j,orig,folder,its,sec=sys.argv[1:];j=Path(j);ids=json.loads((j.parent/'ids').read_text());ii=ids.index(int(orig));CG(get(j),ii).search(folder,int(its),float(sec))
