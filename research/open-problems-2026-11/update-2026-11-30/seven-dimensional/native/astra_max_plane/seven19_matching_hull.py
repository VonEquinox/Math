"""Integer dual prices over whole matched triples, with exact labelled six-dimensional true-cut graph eligibility, source identities, and separately priced remaining true vs noncut four-dimensional roles. Relaxations alone are never called infeasible."""
from pathlib import Path
from itertools import combinations
import sys,os,time,json,ctypes,hashlib,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from seven19_survivor_conflicts import data
from seven19_graph_transfer import small
from four15_real_templates import C
P=lambda a:a.ctypes.data_as(ctypes.c_void_p)
def init(ty,r,mode,g):
 r=Path(r);A,I,E,ub,labels=data(ty,r);S=A[I];ix={int(a):j for j,a in enumerate(I)};raw=[int(a)+(int(b)<<64)for a,b in S['mask']];flags=S['flag'];GA=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];fe=list(combinations(range(7),2));pts=np.arange(1,128,dtype='i');D=np.r_[7-sum((pts>>i^pts>>j)&1 for i,j in GA),[3]*5,[4]*10,-ub];nb=142+len(ub);sg=small();valid7=set(map(int,sg[np.array([int(m).bit_count()==7 for m in sg]) ]));labset={s for m in sg if int(m).bit_count()==8 for s in [int(m)^(1<<j)for j in range(21)if int(m)>>j&1]};LX=np.c_[np.unpackbits(S['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:],(flags[:,None]>>np.arange(15))&1,-E.T].astype(np.int8);choice=[];W=[]
 for k in range(3):
  aa,bb=GA[k];blocks=[(j,)for j in range(8)if j not in (aa,bb)]+[(aa,bb)];mp={v:i for i,z in enumerate(blocks)for v in z};dia=sum(1<<s for s in range(1,128)if (s>>aa^s>>bb)&1==0);fixed=sum(1<<fe.index(tuple(sorted((mp[a],mp[b]))))for j,(a,b)in enumerate(GA)if k!=j);hc=[dia&sum(1<<s for s in range(1,128)if(s>>blocks[i][0]^s>>blocks[j][0])&1)for i,j in fe];ids=np.flatnonzero((flags>>k)&1);edges={i:1<<hc.index(raw[i]&dia)for i in ids};z=[];allowed=(labset|valid7) if mode<=-2 else labset if k==mode else valid7
  for a,b,c in combinations(ids,3):
   gg=fixed|edges[a]|edges[b]|edges[c]
   if gg.bit_count()!=7 or gg not in allowed:continue
   z.append((a,b,c))
  choice.append(z);W.append(LX[np.asarray(z)].sum(1).astype(np.int16))
 # central-three group first, modulo the symmetries fixing it and the 'extra trigger' case
 perm=[(4,5,3,2,0,1,6,7) if ty=='P'else(4,5,2,3,0,1,6,7),(0,1,2,3,4,5,7,6)];perms=[tuple(range(8)),perm[1]]
 if mode not in (0,2):perms+=[perm[0],tuple(perm[0][i]for i in perm[1])]
 edits=[]
 for p in perms:
  d=[]
  for m in range(128):
   j=sum(1<<p[u]for u in range(7)if(m>>u)&1);d.append(j if j<128 else 255^j)
  lookup={v:i for i,v in enumerate(raw)};a=[]
  for q in raw:a.append(lookup[sum(1<<d[j]for j in range(1,128)if q>>j&1)])
  edits.append(a)
 c0=choice[1];lookup={z:j for j,z in enumerate(c0)};cent=[]
 for j,z in enumerate(c0):
  if j==min(lookup[tuple(sorted(p[u]for u in z))]for p in edits):cent.append(j)
 K=ctypes.CDLL(str(r/'price16s.so'));K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,*([ctypes.c_void_p]*4)];best=np.empty(65536,dtype='i');idx=best.copy();pen=np.zeros(len(A),dtype='i');isC=np.zeros(65536,dtype=bool);isC[C]=True;mu=np.where((A['flag']&7)>0)[0]; # outside matching list no marked original row omitted
 all0=np.ones(len(A),dtype=bool);all0[mu]=False
 def features(ids):
  R=A[ids];X=np.zeros((len(R),nb),dtype=np.int16);X[:,:127]=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];X[:,127:142]=(R['flag'][:,None]>>np.arange(15))&1
  for j,i in enumerate(ids):
   if int(i)in ix:X[j,142:]=-E[:,ix[int(i)]]
  return X
 cache=r/f'{ty}-back-native-support';cache.mkdir(exist_ok=True)
 def oracle(y):
  # Cache only for exploration. The independent complete replay trusts none of these scalar maxima.
  key=hashlib.sha256(np.asarray(y,dtype='<i4').tobytes()).hexdigest();f=cache/key
  if f.exists():paid=json.loads(f.read_text())
  else:
   pen[I]=y[142:]@E;pen[mu]+=500000000;K.price(P(A),len(A),P(y),P(best),P(idx),P(pen));h0=np.argmax(np.where(isC,-2000000000,best));h1=np.argmax(np.where(isC,best,-2000000000));paid=[[int(best[z]),int(idx[z])]for z in(h0,h1)];v=LX@y
   for j in range(3):
    sel=np.flatnonzero((flags>>j)&1);i=sel[np.argmax(v[sel])];paid.append([int(v[i]),int(I[i])]);
   f0=cache/(key+'.'+str(os.getpid()));f0.write_text(json.dumps(paid));f0.replace(f)
  z=[paid[0]]
  if g:
   if mode>=0:z.append(paid[2+mode])
   elif mode==-1:z.append(paid[1])
   elif mode==-2:z.append(max(paid[1:]))
   else:z.append(max(paid))
  return [a[0]for a in z],[a[1]for a in z]

 return D,W,choice,cent,[5-g]+([g]if g else []),oracle,features,(A,I,S,GA,LX)
def go(ty,dr,gg,mm,lim):
 g,mode,stop=int(gg),int(mm),int(lim);r=Path(dr);out=r/f'{ty}-back-g{g}-m{mode}';out.mkdir(exist_ok=True);D,W,choices,cent,counts,oracle,ft,cf=init(ty,dr,mode,g);A,I,S,GA,LX=cf;pool=[[set(range(0,len(w),max(1,len(w)//18)))for w in W], [set()for q in counts]];K,Dp=pool;hh=np.zeros(len(D),dtype='i');b,ss=oracle(hh)
 for i,k in enumerate(ss):Dp[i].add(k)
 Y=[np.array(json.loads(f.read_text()),dtype='i')for f in sorted(out.glob('y*.json'))];fast=[];rp=np.array(cent,dtype=int);openq=set(cent);closed=set();frac=[]
 def add(y):
  pp,ii=oracle(y);v=[w@y for w in W];Mx=[int(u.max())for u in v];idx=[int(x.argmax())for x in v];rhs=int(y@D);ub=Mx[0]+Mx[2]+sum(p*c for p,c in zip(pp,counts));cap=rhs-ub-v[1];return cap,pp,ii,Mx,idx
 def absorb(y):
  cap,pp,ii,m,ii0=add(y)
  for j,k in enumerate(ii):Dp[j].add(k)
  for j,k in enumerate(ii0):K[j].add(k)
  return set(int(v)for v in rp[cap[rp]>0]),cap
 for y in Y:
  z,_=absorb(y);closed|=z
 print('mode',ty,g,mode,'native triple active',[len(w)for w in W], 'center orbit',len(cent),'saved cert',len(closed),flush=True)
 for jj in [-1]+cent[:stop]:
  if jj in closed:continue
  for it in range(180):
   ids0=[np.array(sorted(q),dtype=int)for q in K];ids1=[np.array(sorted(q),dtype=int)for q in Dp];groups=[W[j][ids0[j]]for j in (0,2)]+[ft(s)for s in ids1];qs=[1,1,*counts];rhs=D.copy()
   if jj<0:groups.append(W[1][ids0[1]]);qs.append(1)
   else:rhs=rhs-W[1][jj]
   n=sum(map(len,groups));eq=np.zeros((len(groups),n+1));idx=0
   for j,ggg in enumerate(groups):eq[j,idx:idx+len(ggg)]=1;idx+=len(ggg)
   X=np.concatenate(groups);v=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(np.c_[-X.T,-np.ones(len(rhs))]),b_ub=-rhs,A_eq=csc_matrix(eq),b_eq=qs,bounds=(0,None),method='highs');assert v.success
   if v.fun<1.e-8:frac.append(jj);print('relaxed center',jj,'iterations',it,'progress',len(closed),len(frac),flush=True);break
   y=np.rint(-v.ineqlin.marginals*2e6).clip(0,None).astype('i');z,cap=absorb(y);new=z-closed
   if new:(out/f'y{len(Y):05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));Y.append(y);closed|=new;print('separate',jj,it,'new',len(new),'remain',len(openq-closed),'branch minimum',min(cap[list(new)]),flush=True)
   if (jj in closed)or(len(closed)==len(openq)):break
  if len(closed)==len(openq):break
 print('summary',len(closed),len(frac),len(cent),flush=True);(out/'fractional').write_text(json.dumps(frac));(out/'left').write_text(json.dumps(sorted(openq-closed)))
if __name__=='__main__':go(*sys.argv[1:])
