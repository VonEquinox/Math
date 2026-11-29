"""Joint geometric capacity for each possible complete set M of two-fold responders. An arbitrary original solution (also nonmaximal) with that actual M must contribute three new true cuts on each first quotient. Select EXACTLY max(0,3-d_e(M)) SINGLE responders on that quotient. Every other original sheet is deliberately allowed any admissible maximal/wedge supertrace after enlargement; its higher-fold positive features may only increase."""
from itertools import combinations
from pathlib import Path
from collections import Counter
import numpy as np,sys,json,ctypes,os,time
from seven19_warm import Primal
from scipy.optimize import linprog
from seven19_trigger_sources import E,E7,gen
from seven19_eight_response import canonical_maps
from seven19_eight_native import setup,rawtype

def data(g):
 gs=[e for j,e in enumerate(E)if g>>j&1];old,R=gen(gs);H=sorted(R);V=[R[h][0]for h in H];mp=canonical_maps(gs,H);du=[j for j,v in enumerate(V)if sum(x>=0 for x in v)==2];si=[[j for j,v in enumerate(V)if v[e]>=0 and sum(x>=0 for x in v)==1]for e in range(5)];tr=[sum(1<<E7.index(q)for q in combinations(t,2))for t in combinations(range(7),3)];maps=[[du.index(P[j])for j in du]for P in mp];rows=[];gps=[];gpL={};bad=0;badw=0;nvalid=0;nc=0
 full=None
 if os.environ.get('SEVEN_RESP_LOCAL_ENVELOPE'):
  from seven19_graph_transfer import small
  full=np.zeros(1<<21,np.uint8);ff=small();ff=ff[np.array([int(a).bit_count()>=7 for a in ff])];full[ff]=1
  for u in range(21):
   v=full.reshape((-1,2,1<<u));v[:,0]|=v[:,1]
 def bundle(e,mask,r):
  key=(e,mask,r)
  if key in gpL:return gpL[key]
  gi=len(gps);gpL[key]=gi;u=[j for j in si[e]if (mask>>V[j][e]&1)==0];ba=[]
  for t in combinations(u,r):
   m=mask
   for j in t:m|=1<<V[j][e]
   if m.bit_count()!=mask.bit_count()+r or any(m&v==v for v in tr) or full is not None and not full[m]:continue
   ba.append(t)
  gps.append((r,np.asarray(ba,dtype=np.int16).reshape(-1,r) if r else np.empty((int(len(ba)>0),0),dtype=np.int16)));return gi
 for mu in range(1,1<<len(du)):
  ds=[i for i in range(len(du))if mu>>i&1];of={sum(1<<p[j]for j in ds)for p in maps}
  if min(of)!=mu or len(ds)>14:continue
  dm=[du[i]for i in ds];m=old.copy();ok=True
  for j in dm:
   for e,v in enumerate(V[j]):
    if v<0:continue
    if m[e]>>v&1:ok=False
    m[e]|=1<<v
  if not ok or any(t&w==t for t in tr for w in m):continue
  rr=[max(0,7-w.bit_count())for w in m];left=14-len(dm)-sum(rr)
  if left<0:continue
  ig=[bundle(e,m[e],rr[e])for e in range(5)];nc+=1;nvalid+=len(of)
  if any(len(gps[i][1])==0 for i in ig):bad+=1;badw+=len(of);continue
  rows.append((mu,dm,ig,left,len(of)))
 F=[sum(1<<s for s in range(1,128)if (s>>a^s>>b)&1==0)for a,b in gs];F2=[a&b for a,b in combinations(F,2)];X=np.asarray([[h>>s&1 for s in range(1,128)]+[int((h&f).bit_count()==16)for f in F2]for h in H],dtype=np.int32);D=np.array([7-sum((s>>a^s>>b)&1 for a,b in gs)for s in range(1,128)]+[4]*10,dtype='i4')
 print('complete physical-multi inventory',g,len(du),nc,nvalid,'impossible single suppliers',bad,badw,'remaining (orbits,labelled)',len(rows),sum(z[-1]for z in rows),'distinct request families',len(gps),'total actual single bundles',sum(len(z[1])for z in gps),flush=True)
 return H,X,D,gps,rows
class Native:
 def __init__(self,rd,g,exe):
  self.nn=(rd/f'{g}.raw').stat().st_size//18;self.cc=ctypes.CDLL(str(exe));self.b=112;self.ids=np.zeros(self.b,'i4');self.val=self.ids.copy();C=np.ctypeslib.ndpointer(dtype='int32',flags='C_CONTIGUOUS');self.cc.prices.argtypes=[C,ctypes.c_int,C,C];assert self.cc.load(str(rd/f'{g}.raw').encode())==self.nn
 def call(self,y):self.cc.prices(np.ascontiguousarray(y,dtype='i4'),self.b,self.ids,self.val);return max(self.val)
 def get(self,idx):
  ix=np.ascontiguousarray(idx,dtype='i4');out=np.empty((len(ix),137),np.uint8);self.cc.getrows(len(ix),ctypes.c_void_p(ix.ctypes.data),ctypes.c_void_p(out.ctypes.data));return out.astype(float)

def go(rd,g,lb,ub):
 H,X,D,gps,rows=data(g);rel=os.environ.get('SEVEN_LAYER_ORACLE');out=rd/(f'layer-{g}'if rel else f'hull-{g}');out.mkdir(exist_ok=True)
 if rel:
  from seven19_layer_oracle import Layer
  All=Layer(rel)
 else:All=Native(rd,g,rd/'native.so')
 cand={i for i,z in enumerate(rows)if lb<=z[3]<=ub};from seven19_response_minimal import floor
 Fmin=floor(g) if g==186679296 else {};cut=int(os.environ.get('SEVEN_RANK_BOUND','0'))
 if cut:cand={i for i in cand if Fmin.get(rows[i][0],99)>cut and 14-rows[i][3]>cut}
 if os.environ.get('SEVEN_REQUIRE_MINIMAL'):
  _,RV=gen([e for j,e in enumerate(E)if g>>j&1]);vv=[RV[h][0] for h in H];keep=set()
  for i in cand:
   ds=rows[i][1];ct=[sum(vv[j][e]>=0 for j in ds) for e in range(5)]
   if all(any(ct[e]<=3 for e in range(5)if vv[j][e]>=0)for j in ds):keep.add(i)
  cand=keep
 nd=len(cand);orig=set(cand);pool={};closed={};start=time.time();cap=int(os.environ.get('SEVEN_RESTART_SECONDS','100000'))
 def scan(y,M=None,save=False): # every arithmetic conclusion uses this integer support bound
  if M is None:M=All.call(y)
  x=X@y;gmax=np.array([0 if not r else int(np.max(x[t].sum(axis=1))) if len(t) else -10**12 for r,t in gps],dtype=np.int64);rhs=D@y;gone=[]
  for i in cand:
   mu,dm,igs,k,sz=rows[i];gap=int(rhs-(x[dm].sum()+gmax[igs].sum()+k*M))
   if gap<=0:continue
   gone.append(i);closed[i]=(gap,int(M))
  if gone and save:
   v=out/f'p{len(list(out.glob("p*.json"))):05d}.json';v.write_text(json.dumps(y.tolist(),separators=(',',':')));v.with_suffix('.cap').write_text(str(int(M)))
  cand.difference_update(gone);return len(gone)
 for f in sorted(out.glob('p*.json'))+sorted((rd/f'cone-{g}').glob('p*.json')):
  cf=f.with_suffix('.cap')
  y=np.array(json.loads(f.read_text()),dtype='i4')
  if cf.exists():M=int(cf.read_text())
  else:M=int(All.call(y));cf.write_text(str(M))
  scan(y,M)
 if os.environ.get('SEVEN_TRANSFER_SNAPSHOT'):
  snap=Path(os.environ['SEVEN_TRANSFER_SNAPSHOT']);sp=np.loadtxt(snap,dtype='i4',skiprows=1);gg=np.loadtxt(str(snap)+'.caps',dtype='i4').reshape(-1);assert len(sp)==len(gg)
  for y,k0 in zip(sp,gg):scan(y,int(k0))
 print('genuine source-indexed initial after cached prices',len(cand),'of',nd,flush=True)
 from itertools import permutations
 gg=[q for i,q in enumerate(E)if g>>i&1];edges={e:i for i,e in enumerate(gg)};pairs=list(combinations(range(5),2));aut=[]
 for pm in permutations(range(8)):
  z=[tuple(sorted((pm[a],pm[b])))for a,b in gg]
  if set(z)!=set(gg):continue
  move=[edges[e]for e in z];pt=[]
  for s in range(1,128):
   h=sum(1<<pm[j]for j in range(7)if s>>j&1);pt.append(min(h,255^h)-1)
  ids=pt+[127+pairs.index(tuple(sorted((move[i],move[j]))))for i,j in pairs];aut.append(np.argsort(ids))
 idx0=np.linspace(0,All.nn-1,1000,dtype='i4');sel=set(map(int,idx0));AA=All.get(idx0)
 for theta in sorted(orig,key=lambda i:(rows[i][3],len(rows[i][1]),i)):
  if theta not in cand:continue
  if time.time()-start>cap:print('bounded discovery checkpoint, exact certificates are retained',len(cand),flush=True);return
  mu,dm,igs,k,sz=rows[theta];req=D-X[dm].sum(axis=0);active=[set([0])if gps[i][0] else set() for i in igs];closedcount=0
  mdl=Primal(6);roles=[k]+[int(gps[i][0]>0)for i in igs];mdl.change(req,roles)
  if k:mdl.cols(AA,0)
  for j,i in enumerate(igs):
   r,cs=gps[i]
   if r:mdl.cols(X[cs[[0]]].sum(axis=1),1+j)
  for turn in range(140):
   v,z=mdl.solve()
   if v<=1e-8:break
   y=np.maximum(0,np.rint(z[:137]*200000)).astype('i4');M=All.call(y);closedcount+=scan(y,M,True)
   for perm in aut[1:]:closedcount+=scan(y[perm],M,True)
   if theta not in cand:break
   if k:
    add=np.array([int(j)for j,pr in zip(All.ids,All.val)if pr>z[137]*200000-135 and int(j)not in sel],dtype=np.int32)
    if len(add):
     aadd=All.get(add);mdl.cols(aadd,0);AA=np.vstack([AA,aadd]);sel.update(add)
   x=X@z[:137]
   for j,i in enumerate(igs):
    r,cs=gps[i]
    if not r:continue
    wt=x[cs].sum(axis=1);q=np.flatnonzero(wt>z[138+j]+1e-8)
    if len(q):
     q=[int(a)for a in q[np.argsort(-wt[q])[:22]]if int(a)not in active[j]]
     if q:active[j].update(q);mdl.cols(X[cs[q]].sum(axis=1),1+j)
  if len(sel)>6500:
   ii=np.fromiter(sorted(sel),dtype=np.int32);ii=ii[np.linspace(0,len(ii)-1,5000,dtype=np.int32)];sel=set(ii.tolist());AA=All.get(ii)
  print('joint all-M',g,'left',k,'M',mu,'closed target',theta not in cand,'new',closedcount,'remaining',len(cand),'active',len(AA),'steps',turn,flush=True)
  (out/f'open{lb}-{ub}.json').write_text(json.dumps([rows[i][0]for i in sorted(cand)]))
 print('finished range',lb,ub,'original',nd,'uncertified',len(cand),flush=True)
if __name__=='__main__':go(Path(sys.argv[1]),*map(int,sys.argv[2:5]))
