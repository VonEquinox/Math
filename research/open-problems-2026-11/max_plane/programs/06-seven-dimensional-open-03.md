# 七维七重：已排分支与开放边界：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-474a313b33e7"></a>

### astra_max_plane/seven19_sixgraph_features.py

~~~~~~py
"""Optional stronger five-cut graph features: in each true 6D projection its maximal cut graph is simple triangle-free with >=7 edges and hence degrees <=5. A residual trace extendible to any prohibited edge consumes a real shared slot. Aggregate across the full graph action. Original seven-dimensional coefficients may be arbitrary."""
from itertools import combinations
import numpy as np
class SixFeatures:
 def __init__(self,E,aut):
  indices={};records=[];bounds=[];X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=int)
  def rep(a):return (a&-a).bit_length()-1
  for e0,e in enumerate(E):
   i,j=e;key=lambda l:(1<<i)|(1<<j) if l in e else 1<<l;cls=sorted(set(key(v)for v in range(8)));F=list(combinations(cls,2));fixed={tuple(sorted((key(a),key(b))))for a,b in E if (a,b)!=e};eq=X[:,i]==X[:,j];unc=[]
   for a,b in F:
    u=eq&(X[:,rep(a)]==X[:,rep(b)]);m=sum(1<<(v-1)for v,b in enumerate(u,1)if b);unc.append((m%2**64,m>>64))
   rows=[]
   for kind,sets in [('degree',[(s,)for s in cls]),('edge',F),('triangle',list(combinations(cls,3)))]:
    for ss in sets:
     L=[l for l,p in enumerate(F)if (ss[0]in p if kind=='degree' else set(p)<=set(ss))];ub={'degree':5,'edge':1,'triangle':2}[kind]-sum(F[l]in fixed for l in L);assert ub>=0
     def act(p):
      def pm(v):return sum(1<<p[i] for i in range(8)if v>>i&1)
      return (tuple(sorted((p[e[0]],p[e[1]]))),kind,tuple(sorted(pm(s) for s in ss)))
     ky=min(act(p)for p in aut)
     if ky not in indices:indices[ky]=len(bounds);bounds.append(0)
     jx=indices[ky];bounds[jx]+=ub;rows.append((jx,L))
   records.append((np.array(unc,dtype=np.uint64),rows))
  self.records=records;self.rhs=-np.array(bounds,dtype=np.int16)
 def features(self,inc):
  n=len(inc);m=np.packbits(np.c_[inc,np.zeros(n,dtype=np.int8)],axis=1,bitorder='little').copy().view('<u8');out=np.zeros((n,len(self.rhs)),dtype=np.int16)
  for un,parts in self.records:
   hit=((m[:,0:1]&un[:,0])==0)&((m[:,1:2]&un[:,1])==0)
   for i,L in parts:out[:,i]-=np.any(hit[:,L],axis=1)
  return out

~~~~~~


<a id="item-0ce179b09c6e"></a>

### astra_max_plane/seven19_skinny_prices.py

~~~~~~py
"""Small-memory, integer-verified group pricing. Keep rows for only the maximising slot choices instead of ever constructing the huge full LP. Floating simplex is a proposal; every NO verified by a strict integer bound."""
from seven19_bulk_orbit_prices import get
from scipy.optimize import linprog
from pathlib import Path
import numpy as np,sys,json,time,os
def cmpcase(J,k,itmax=85,seconds=2):
 e,pr=J['profiles'][k];p=len(J['layers']);D0=np.asarray(J['target']);d=np.r_[D0,-D0[:p]-np.asarray(e)[J['layers']]];q=np.array([c for i,c in pr]);O=[J['options'][str(i)]for i,n in pr]
 if not all(map(len,O)):return ['empty']
 V=[np.c_[w,-w[:,:p]]for w in O];U=[np.full(len(w),c,dtype='int8')for w,c in zip(V,q)];m=len(d);g=len(q)
 for t in range(3):
  if any(not np.any(u)for u in U):return ['coord']
  mx=np.stack([w[u>0].max(axis=0)for w,u in zip(V,U)]).astype('int64');gap=q@mx-d
  if gap.min()<0:return ['coord']
  change=False
  for j,(w,u)in enumerate(zip(V,U)):
   for z in range(len(d)):
    loss=mx[j,z]-w[:,z];b=gap[z];ix=(loss>0)&(loss*u>b)
    if np.any(ix):u[ix]=b//loss[ix];change=True
  if not change:break
 if any(sum(map(int,u))<k for u,k in zip(U,q)):return ['coord']
 V=[v[u>0]for v,u in zip(V,U)];U=[u[u>0]for u in U]
 # Configuration table uses one actual multiset per row; oracle obtained by real/int highest slots with capacities.
 def best(y):
  A=[];vals=[]
  for v,u,n in zip(V,U,q):
   w=v@y;ix=np.argsort(w)[::-1];uu=u[ix];w0=np.cumsum(uu)-uu;sel=w0<n;ii=ix[sel];mult=np.minimum(uu[sel],n-w0[sel]);A.append(mult@v[ii]);vals.append(mult@w[ii])
  return A,vals
 zz=[]
 for j,a in enumerate(best(np.zeros(m,dtype='int64'))[0]):r=np.zeros(m+g);r[:m]=a;r[m+j]=-1;zz.append(r)
 bnd=[(0,1)]*m+[(None,None)]*g;c=np.r_[-d,np.ones(g)];eq=np.r_[np.ones(m),np.zeros(g)][None,:];deadline=time.monotonic()+seconds
 for it in range(itmax):
  if time.monotonic()>deadline:break
  z=linprog(c,A_ub=np.asarray(zz),b_ub=np.zeros(len(zz)),A_eq=eq,b_eq=[1.],bounds=bnd,method='highs',options={'threads':1}); 
  if not z.success:return
  y=np.maximum(0,z.x[:m]);aa,vals=best(y);err=np.array(vals)-z.x[m:];sg=y@d-sum(vals)
  if sg>1e-9:
   for scale in (100000,100000000):
    w=np.rint(scale*y).astype('int64');assert w.min()>=0
    vv=best(w)[1]
    if sum(map(int,vv))<int(w@d):return ['p',[[int(i),int(w[i])]for i in np.flatnonzero(w)]]
  bad=np.flatnonzero(err>1e-8)
  if not len(bad):return
  for j in bad:r=np.zeros(m+g);r[:m]=aa[j];r[m+j]=-1;zz.append(r)
def run(f,dr,seconds,N):
 J=get(f);dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);K=[]
 for k in range(len(J['profiles'])):
  fd=dr/f'case{k:04d}.json'
  if not fd.exists()or json.loads(fd.read_text())['st']=='open':K.append(k)
 r=np.random.default_rng(4019);r.shuffle(K);print('start',len(K),'limited',N,flush=True)
 for j,k in enumerate(K[:N]):
  z=cmpcase(J,k,seconds=seconds)
  if z:
   fd=dr/f'case{k:04d}.json';tmp=fd.with_suffix('.skinny');tmp.write_text(json.dumps(dict(st='NO',tree=z),separators=(',',':')));os.replace(tmp,fd)
  if j%30==0:print(k,bool(z),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]))

~~~~~~


<a id="item-586e9bb8530f"></a>

### astra_max_plane/seven19_star_graded.py

~~~~~~py
"""All 6414 star-five profiles: cold verification across a hierarchy of graph-stabilizer refinements. The incidence constraints become stricter; no invariant solution is assumed. Re-read the identical original Walsh signature at each local index. Direct reduced prices and complete integer splits in four grades."""
from pathlib import Path
import sys,json,gzip,tempfile
from seven19_fast_cert_audit import get,run
P=Path(__file__).resolve().parent;C=P/'certificate_examples'/'seven19_p5_g220332032_grades.json.gz'
def stageids(folder):
 r=Path(folder);t=r/'tstar';h=r/'h220332032';x=r/'t220332032';ids=lambda p:list(map(int,p.read_text().strip('[]\n ').replace(',',' ').split()))
 return [[list(range(6414)),r/'g220332032.json',r/'g220332032'],[ids(h/'ids'),h/'extra.json',h/'cases'],[ids(x/'ids'),x/'m2.json',x/'m2'],[ids(t/'ids'),t/'m23.json',t/'s23']]
def archive(root):
 stages=stageids(root);R=[];covered=set()
 for ix,jf,dir in stages:
  T={}
  for k,o in enumerate(ix):
   if o in covered:continue
   f=dir/f'case{k:04d}.json'
   if not f.exists():continue
   j=json.load(open(f))
   if j['st']=='NO':T[str(k)]=j['tree'];covered.add(o)
  R.append([ix,T])
 assert covered==set(range(6414));print('stored proof grade counts',[len(t)for ids,t in R],flush=True)
 with gzip.open(C,'wt',compresslevel=9)as f:json.dump(R,f,separators=(',',':'))
 return [r[1]for r in stages]
def audit(files):
 R=json.load(gzip.open(C,'rt'));assert len(R)==len(files)==4;J0=get(files[0])['profiles'];covered=set()
 with tempfile.TemporaryDirectory()as d:
  for j,((ix,T),file)in enumerate(zip(R,files)):
   J=get(file);assert list(J['profiles'])==[J0[k]for k in ix]
   assert len(ix)==len(set(ix));now={ix[int(i)]for i in T};assert not now&covered;covered|=now
   f=Path(d)/f'p{j}.gz'
   with gzip.open(f,'wt')as w:json.dump(T,w)
   run(file,f,set(range(len(ix)))-set(map(int,T)))
 assert covered==set(range(6414));print('PASS all 6414 labelled spectral strata for the entire seven-dimensional star-five graph; not a symmetry conjecture',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--pack':audit(archive(sys.argv[2]))
 else:audit(sys.argv[1:])

~~~~~~


<a id="item-048ee1f77ca1"></a>

### astra_max_plane/seven19_survivor_assign.py

~~~~~~py
"""Integral matching-slot certificates, not a fractional aggregate. For each of the three disjoint mandatory folds identify any three distinct noncut rows creating genuine cuts. Even if a fold creates more, three may be chosen; no row can serve two disjoint folds. Conditional on the integer assignment of these nine specified roles, already computed integer prices get tighter role maxima."""
from seven19_survivor_conflicts import dt
from four15_real_templates import C,E
import numpy as np,sys,ctypes,json,os,time
from pathlib import Path
from itertools import combinations
from functools import cache
def build(ty,root):
 r=Path(root);A=np.memmap(r/f'{ty}16.bin',dtype=dt,mode='r');tag='T13';L=np.load(r/f'{tag}.npy');rows=np.unique(L);inv={int(v):i for i,v in enumerate(rows)};K=ctypes.CDLL(str(r/'price16.so'));P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p];bi=np.empty(65536,dtype='i');ix=bi.copy();sources=sorted((r/f'{ty}-{tag}-prices').glob('y*.json'));cache=r/f'{ty}-T13-assignprice.npz';S=np.arange(1,128,dtype='i');G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>i^S>>j)&1 for i,j in G),[3]*5,[4]*10];t=np.where((A['flag']&7)>0)[0];X=A[t];bits=np.unpackbits(X['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];Xf=(X['flag'][:,None]>>np.arange(15))&1;F=np.c_[bits,Xf];Cidx=[[(X['base']==h)&((X['flag']&(1<<j))>0)for j in range(3)]for h in C];W=[];T=[];M=[];U=[];
 if cache.exists():
  u=np.load(cache);assert np.array_equal(u['r'],rows);W=u['w'].tolist();T=u['t'].tolist();M=u['m'].tolist();U=u['u'].tolist()
 start=len(W)
 for f in sources[start:]:
  y=np.array(json.load(open(f)),dtype='i');K.price(P(A),len(A),P(y),P(bi),P(ix));v=F@y;M.append(bi[rows].tolist());T.append(int(D@y));mx=[[int(np.max(v[a],initial=-100000000))for a in z]for z in Cidx];U.append(mx);W.append(y.tolist())
 np.savez_compressed(cache,w=np.array(W,dtype='i'),t=np.array(T,dtype='i'),m=np.array(M,dtype='i'),u=np.array(U,dtype='i'),r=rows)
 print('exact price rows',len(W),'new',len(W)-start,'template base roles',len(rows),'matched sheets',len(t),flush=True);return rows,np.array(T,dtype='i'),np.array(M,dtype='i'),np.array(U,dtype='i'),L
def assignments(edges,den):
 # 3 distinct slots on each match (same base role may occur several times). Sort the result into multiplicities before deduplication.
 R=tuple(C.index(int(h))for h in edges);K=[tuple(i for i,r in enumerate(R)if den[r,j]>-1000000)for j in range(3)];Q=set()
 for a in combinations(K[0],3):
  aa=set(a)
  for b in combinations([v for v in K[1]if v not in aa],3):
   used=aa|set(b)
   for c in combinations([v for v in K[2]if v not in used],3):
    sig=tuple(sorted(3*R[i]+z for z,sub in enumerate((a,b,c))for i in sub));Q.add(sig)
 if not Q:return np.zeros((0,30),dtype=np.int8)
 return np.array([[row.count(j)for j in range(30)]for row in sorted(Q)],dtype=np.int8)
def go(ty,r,manual=None):
 rows,target,M,U,L=build(ty,r);iv=np.zeros(65536,dtype='i');iv[rows]=np.arange(len(rows));li=iv[L];base=np.zeros(len(L),dtype='i')-100000000;R=Path(r)
 for t,m in zip(target,M):base=np.maximum(base,t-m[li].sum(axis=1))
 qq=np.flatnonzero(base<=0).tolist()if manual is None else json.loads(Path(manual).read_text());print('true unseparated before matching',len(qq),flush=True);qleft=[];swept=0;cnt=0;maxleft=0;rt=[];gener={};vg=np.array([M[:,iv[h],None]-U[:,i,:]for i,h in enumerate(C)],dtype=np.int32).transpose(1,0,2).reshape(len(M),30);ve=(U[0]>-1000000);vg=np.clip(vg,0,10000000)
 for k in qq:
  ed=tuple(L[k,:11]);assert all(h in C for h in ed);At=gener.get(ed)
  if At is None:At=assignments(ed,U[0]);gener[ed]=At
  c0=target-M[:,li[k]].sum(axis=1);order=np.argsort(-c0);rows0=np.arange(len(At));tot=len(rows0)
  for ii in order:
   if not len(rows0):break
   zz=At[rows0]@vg[ii]+c0[ii];rows0=rows0[zz<=0]
  if len(rows0):qleft.append(k);maxleft=max(maxleft,len(rows0));rt.append([int(k),At[rows0].tolist()])
  cnt+=len(rows0);swept+=tot
 print('certified or residual',ty,'isolated projected templates open',len(qleft),'of',len(qq),'individual integer matching assignments alive',cnt,'of',swept,'worst',maxleft,flush=True)
 (R/f'{ty}-trueassign-residual').write_text(json.dumps(qleft));(R/f'{ty}-trueassign-tail').write_text(json.dumps(rt,separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-c4173ff8d4d9"></a>

### astra_max_plane/seven19_survivor_compress.py

~~~~~~py
"""Compress any independently valid full set of native prices to greedy set cover; the separate verifier must regenerate the Cramer atlas and max payoffs."""
from pathlib import Path
import ctypes,numpy as np,json,sys
def run(ty,cd,tag):
 w=Path(cd);L=np.load(w/f'{tag}.npy');n=len(L);N=(w/f'{ty}16.bin').stat().st_size//20;M=np.memmap(w/f'{ty}16.bin',dtype=np.uint8,mode='r');I=ctypes.c_void_p;P=lambda a:a.ctypes.data_as(I);K=ctypes.CDLL(str(w/'price16.so'));K.price.argtypes=[I,ctypes.c_int,I,I,I];best=np.empty(65536,dtype='i');ix=best.copy();W=[np.array(json.load(open(f)),dtype='i')for f in sorted((w/f'{ty}-{tag}-prices').glob('y*.json'))];s=np.arange(1,128,dtype=int);E=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];d=np.r_[7-sum((s>>i^s>>j)&1 for i,j in E),[3]*5,[4]*10];sets=[]
 for y in W:
  K.price(P(M),N,P(y),P(best),P(ix));bits=np.packbits(d@y>best[L].astype('int64').sum(axis=1),bitorder='little');sets.append(int.from_bytes(bits.tobytes(),'little'))
 left=(1<<n)-1;sel=[]
 while left:
  j=max(range(len(W)),key=lambda i:(sets[i]&left).bit_count());nz=(sets[j]&left).bit_count()
  if not nz:break
  sel.append(j);left&=~sets[j]
 print('set cover',ty,tag,n-left.bit_count(),'of',n,len(W),'->',len(sel),flush=True)
 if left:return
 path=Path(__file__).resolve().parent/f'certificate_examples/seven19_survivor_{ty}_{tag}.json';path.write_text(json.dumps([[[int(i),int(W[j][i])]for i in np.flatnonzero(W[j])]for j in sel],separators=(',',':')))
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-9693e4ab52e7"></a>

### astra_max_plane/seven19_survivor_conflicts.py

~~~~~~py
"""Exact resource constraints for 6D genuine cut images on each initial true-cut contraction: every new edge at most one, every two that close a triangle against a fixed old edge at most one, and any three forming a triangle at most two. Only ~100 of 7.8 million native orientations trigger such a 6D cut, which permits sparse exact pricing without a large extra file."""
from pathlib import Path
from itertools import combinations
import numpy as np,ctypes,json,sys,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from seven19_graph_transfer import transfer
dt=np.dtype([('mask','<u8',2),('base','<u2'),('flag','<u2')])
def data(ty,root):
 h=Path(root);A=np.memmap(h/f'{ty}16.bin',dtype=dt,mode='r');I=np.where((A['flag']&31)>0)[0];S=A[I];G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];e7=list(combinations(range(7),2));bk=[int(x[0])+(int(x[1])<<64)for x in S['mask']];events=[];UB=[];labels=[];idx={int(i):u for u,i in enumerate(I)}
 for k,e in enumerate(G):
  a,b=e;labels0=[(j,)for j in range(8)if j not in e]+[e];loc={v:i for i,g in enumerate(labels0)for v in g};Told={tuple(sorted((loc[c],loc[d])))for c,d in G if(c,d)!=e};Q=sorted(j for j,ed in enumerate(e7)if ed not in Told);cutm=[];diag=sum(1<<m for m in range(1,128)if (m>>a^m>>b)&1==0)
  for c,d in e7:
   u,v=labels0[c][0],labels0[d][0];cutm.append(diag&sum(1<<m for m in range(1,128)if (m>>u^m>>v)&1))
  hit=np.array([cutm.index(bm&diag)if (S['flag'][j]>>k)&1 else-1 for j,bm in enumerate(bk)]);used=sorted(set(hit.tolist())-{-1});assert all(j in Q for j in used)
  for t in (1,2,3):
   for ss in combinations(used,t):
    edges={e7[j]for j in ss};new=Told|edges
    tri=any(all(tuple(sorted(x))in new for x in combinations(w,2))for w in combinations(range(7),3))
    if t>1 and not tri:continue
    if t==3 and any(any(all(tuple(sorted(x))in(Told|{e7[i]for i in uu})for x in combinations(w,2))for w in combinations(range(7),3))for uu in combinations(ss,2)):continue
    events.append(np.isin(hit,ss).astype(np.int8));UB.append(1 if t<=2 else 2);labels.append((k,ss))
 return A,I,np.array(events,dtype=np.int8),np.array(UB,dtype=int),labels
def run(ty,root,tag='T13',manual=None):
 h=Path(root);A,I,E,UB,labels=data(ty,h);L=np.load(h/f'{tag}.npy');N=len(A);la=Path(__file__).resolve().parent;out=h/f'{ty}-{tag}-ec';out.mkdir(exist_ok=True);B=h/f'{ty}-{tag}-prices';qt=json.loads((B/'relaxed').read_text())if manual is None else json.loads(Path(manual).read_text());aids=set(map(int,I));INV={v:i for i,v in enumerate(I.tolist())};pool=set(json.loads((B/'pool').read_text()))|aids;K=ctypes.CDLL(str(h/'price16s.so'));P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,*([ctypes.c_void_p]*4)];best=np.empty(65536,dtype='i');ix=best.copy();pen=np.zeros(N,dtype=np.int32);S=np.arange(1,128,dtype=np.int32);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>u^S>>v)&1 for u,v in G),[3]*5,[4]*10,-UB];done=set();ys=sorted(out.glob('y*.json'));tot=len(L)
 def sep(y):
  pen[I]=y[142:]@E;K.price(P(A),N,P(y),P(best),P(ix),P(pen));pool.update(map(int,ix[best>-10**8]));return D@y-best[L].astype(np.int64).sum(axis=1)
 for f in ys:done|=set(np.where(sep(np.array(json.loads(f.read_text()),dtype='i'))>0)[0])
 for t in qt:
  if t in done:continue
  F,m=np.unique(L[t],return_counts=True);look={f:j for j,f in enumerate(F)}
  for it in range(65):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];G0=np.array([look[f]for f in A['base'][ids]]);n=len(ids);R=A[ids];M=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];flags=(R['flag'][:,None]>>np.arange(15))&1;C=np.zeros((len(ids),len(UB)),dtype='i1')
   for j,v in enumerate(ids):
    if int(v)in aids:C[j]=-E[:,INV[int(v)]]
   X=np.c_[M,flags,C];eq=np.c_[(G0[:,None]==np.arange(len(F))).T,np.zeros(len(F))];aa=np.c_[-X.T,-np.ones(len(D))];ss=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-D,A_eq=csc_matrix(eq),b_eq=m,bounds=(0,None),method='highs',options={'presolve':True});assert ss.success
   if ss.fun<1e-7:print('still relaxed',t,it,flush=True);break
   y=np.rint(-ss.ineqlin.marginals*2e6).clip(0,None).astype('i');gg=sep(y);add=set(np.flatnonzero(gg>0))-done
   if add:
    q=out/f'y{len(ys):05d}.json';q.write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(q);done|=add;print('new native conflict',t,it,'captures',len(set(qt)&done),'of current',len(qt),'templates',len(done),'of',tot,flush=True)
   if t in done:break
 print('gap',len(qt),'->',len(set(qt)-done),'complete source scope',len(done),flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-57efba3a943d"></a>

### astra_max_plane/seven19_survivor_jointprofile.py

~~~~~~py
"""Joint contingency bound for the original 14 Walsh-frequency slots and the fourteen prescribed four-dimensional true trace roles. Fix y and maximize total score over a bipartite matching (integer upper used via explicit matching dual or two much smaller upper envelopes). An uncovered frequency is explicitly retained."""
from pathlib import Path
import numpy as np,itertools,json,sys,time,os
from scipy.optimize import linear_sum_assignment
from seven19_survivor_conflicts import dt
def run(ty,dr,caseq=None):
 r=Path(dr);M=np.memmap(r/f'{ty}16.bin',dtype=dt,mode='r');L=np.load(r/'T13.npy');P0=r/f'{ty}-T13-prices';todo=json.loads((P0/'relaxed').read_text())if caseq is None else json.loads(Path(caseq).read_text());Y=np.array([json.load(open(f))for f in sorted(P0.glob('y*.json'))],dtype=np.int32);S=np.arange(1,128,dtype=np.int32);lay=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>i^S>>j)&1 for i,j in G),[3]*5,[4]*10].astype(np.int32);Tabs=[tuple(map(int,l.split()[:4]))for l in(r.parent/'base/walsh-q').read_text().splitlines()];tabid={s:i for i,s in enumerate(Tabs)};pr=[[(int(x.split(':')[0]),int(x.split(':')[1]))for x in a.split('|')[1].split()]for a in(r.parent/'p5').read_text().splitlines()];W=[np.array([i for i,n in c for v in range(n)],dtype=np.int32)for c in pr];assert all(len(q)==14 for q in W)and len(W)==6414;patt=[]
 for P,q in zip(pr,W):
  a=np.array([j for j,n in P],dtype=np.int32);m=np.array([n for j,n in P],dtype=np.int16);patt.append((a,m))
 cc=r/f'{ty}-T13-assignprice.npz';cached=np.load(cc)if cc.exists()else None
 if cached is not None:Y=cached['w'];Tcache=cached['t'];Mc=cached['m'];rv=cached['r'];inv0={int(u):i for i,u in enumerate(rv)}
 out=r/f'{ty}-T13-contingency';out.mkdir(exist_ok=True);rnd=np.random.default_rng(275)
 for c in todo:
  dest=out/f'{c}.json'
  if dest.exists():continue
  h,occ=np.unique(L[c],return_counts=True);include=np.where(np.isin(M['base'],h))[0];A=M[include];d={v:j for j,v in enumerate(h)};gg=np.array([d[v]for v in A['base']],dtype=int);cu=np.repeat(np.arange(len(h)),occ);x=np.unpackbits(A['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int16);sums=np.stack([x[:,lay==k].sum(axis=1)for k in range(4)],axis=1);sig=np.array([tabid[tuple(z)]for z in sums],dtype=np.int32);F=np.c_[x,(A['flag'][:,None]>>np.arange(15))&1].astype(np.int16);nr=len(Tabs);allow=np.zeros((nr,len(h)),dtype=bool);allow[sig,gg]=True;P=[];den=[]
  for j,(p,m)in enumerate(patt):
   zz=allow[p];u=zz.any(axis=1)
   if not np.all(u)or not np.all(zz.any(axis=0)):continue
   a,b=linear_sum_assignment(allow[W[j]][:,cu],maximize=True)
   if len(a)==14 and np.all(allow[W[j]][a,cu[b]]):P.append(j)
  P0n=len(P);T=Y@D;ng=np.stack([np.max(F[gg==j],axis=0)for j in range(len(h))])
  # Counterfactually pool all original signatures first to rank useful prices by proximity. Exact per-slot maxima computed below, no pruning from this score.
  res=[];Tx=-np.inf; pool=Y
  if cached is not None:res=(Tcache-Mc[:,[inv0[int(v)]for v in L[c]]].sum(axis=1)).tolist()
  else:
   for kk in range(0,len(Y),20):
    val=F@Y[kk:kk+20].T;mz=np.stack([val[gg==j].max(axis=0)for j in range(len(h))]);res.extend((T[kk:kk+20]-occ@mz).tolist())
  old=P.copy();used=[]
  for yi in np.argsort(-np.array(res))[:90]:
   if not P:break
   y=Y[yi];val=F@y;mx=np.full((nr,len(h)),-100000000,dtype=np.int32);np.maximum.at(mx,(sig,gg),val);rhs=int(T[yi]);stay=[]
   for k in P:
    a,m=patt[k];b=mx[a];up=min(int(m@b.max(axis=1).astype(np.int64)),int(occ@b.max(axis=0).astype(np.int64)))
    if up>=rhs:
     w=mx[W[k]][:,cu];i,j=linear_sum_assignment(w,maximize=True);up=int(w[i,j].astype(np.int64).sum())
    if up>=rhs:stay.append(k)
   if len(stay)<len(P):used.append([int(yi),len(P)-len(stay)]);P=stay
  d0=dict(template=int(c),hall_pass=P0n,remaining=P,prices=used);dest.write_text(json.dumps(d0,separators=(',',':')));print(ty,'template',c,'native options',len(A),'compatible src profiles',P0n,'remaining strict',len(P),'prices',len(used),flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-aff12178248b"></a>

### astra_max_plane/seven19_survivor_pairtree.py

~~~~~~py
"""Exact original (not section-only) integer feasibility for ONE four-dimensional template and ONE complete seven-dimensional Walsh profile, retaining the shared type/role transportation. A YES necessarily gives all 127 original hits; a NO price tree is separately replayed with integer maxima. Nothing numerical is counted as NO."""
from seven19_survivor_conflicts import dt
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
import numpy as np,json,sys,time,os
def loadpair(ty,r,t):
 r=Path(r);L=np.load(r/'T13.npy');A=np.memmap(r/f'{ty}16.bin',mode='r',dtype=dt);F,cnt=np.unique(L[t],return_counts=True);ids=np.where(np.isin(A['base'],F))[0];R=A[ids];G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];p=np.arange(1,128,dtype='i');D=np.r_[7-sum((p>>i^p>>j)&1 for i,j in G),[3]*5,[4]*10];bits=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];lay=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);H=np.column_stack([bits[:,lay==j].sum(axis=1)for j in range(4)]);tab={tuple(map(int,l.split()[:4])):i for i,l in enumerate((r.parent/'base/walsh-q').read_text().splitlines())};ss=np.array([tab[tuple(h)]for h in H]);XX=np.c_[bits,(R['flag'][:,None]>>np.arange(15))&1].astype(np.int8);pr=[[(int(z.split(':')[0]),int(z.split(':')[1]))for z in l.split('|')[1].split()]for l in(r.parent/'p5').read_text().splitlines()];return F,cnt,ids,R,D,ss,XX,pr
def work(ty,dr,sec=2.0):
 r=Path(dr);src=r/f'{ty}-T13-contingency';out=r/f'{ty}-T13-pairtrees';out.mkdir(exist_ok=True);tot={}
 for f in sorted(src.glob('*.json')):
  z=json.loads(f.read_text());t=z['template'];F,cnt,ids,R,D,ss,XX,pr=loadpair(ty,dr,t)
  for p in z['remaining']:
   dst=out/f'{t}-{p}.json'
   if dst.exists()and json.loads(dst.read_text())['st']=='NO':continue
   P,Q=zip(*pr[p]);Z=np.array([ss==h for h in P],dtype=np.int8).T;ok=Z.sum(axis=1)>0;X=np.c_[XX,Z,-Z];M={str(int(h)):X[ok&(R['base']==h)]for h in F};J=dict(options=M,target=np.r_[D,Q,-np.array(Q)].tolist(),profiles=[([],list(zip(F.tolist(),cnt.tolist())))],layers=[]);v=solve(J,0,time.monotonic()+float(sec));st=v['st']
   if st=='NO':test(J,0,v['tree'])
   if st=='yes':
    rr=np.concatenate([ids[ok&(R['base']==h)]for h in F]);v['rows']=[int(rr[k])for k,n in v['wit']for j in range(n)]
   dst.write_text(json.dumps(v,separators=(',',':')));tot[st]=tot.get(st,0)+1;print('verified pair',ty,t,p,'rows',sum(map(len,M.values())),st,v.get('nodes'),flush=True)
 print('batch',tot,flush=True)
if __name__=='__main__':work(*sys.argv[1:])

~~~~~~


<a id="item-3550902d049a"></a>

### astra_max_plane/seven19_survivor_phase13.py

~~~~~~py
"""Construct a sparse, rigorously replayable complete incidence-price cover of the 13-true-cut face, except the explicit separate terminal profile trees. Cache for speed in discovery only; a fresh geometric price verifier recalculates all maxima."""
from seven19_survivor_assign import build
from pathlib import Path
import numpy as np,sys,json
P=Path(__file__).resolve().parent
def go(ty,dr):
 r=Path(dr);rows,t,m,u,L=build(ty,r);w=np.load(r/f'{ty}-T13-assignprice.npz')['w'];iv=np.zeros(65536,dtype=np.uint16);iv[rows]=np.arange(len(rows));ll=iv[L];n=len(L);tailp=P/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json';tail=set(map(int,json.loads(tailp.read_text())['templates']));live=(1<<n)-1-sum(1<<i for i in tail);sets=[];print('computing exact geometric template price sets',len(w),n,'except',sorted(tail),flush=True)
 for i in range(len(w)):
  bits=np.packbits(t[i]>m[i,ll].sum(axis=1,dtype=np.int64),bitorder='little');sets.append(int.from_bytes(bits.tobytes(),'little'))
 cover=0
 for z in sets:cover|=z
 missing=live&~cover
 print('single capacity phase uncovered after joint tails',missing.bit_count(),flush=True)
 if missing:return
 yy=[];scopes=[]
 while live:
  i=max(range(len(sets)),key=lambda j:(live&sets[j]).bit_count());new=live&sets[i];assert new;raw=new.to_bytes((n+7)//8,'little');take=np.flatnonzero(np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little'));scopes.append(np.unique(L[take]).tolist());yy.append([[int(j),int(w[i,j])]for j in np.flatnonzero(w[i])]);live&=~sets[i]
 out=P/f'certificate_examples/seven19_survivor_{ty}_T13.json';out.write_text(json.dumps({'prices':yy,'scopes':scopes},separators=(',',':')));print('sparse exact capacity sets',len(yy),'disjoint terminal templates',len(tail),'full templates',n,flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-12cb3a38032b"></a>

### astra_max_plane/seven19_survivor_replay.py

~~~~~~py
"""From primitive candidates, 4D complete raw Boolean traces and sparse integer price certificates. No numerical optimizer; graph-conditioned geometry and native 4D mask/6D,5D true-cut checking by independent source equations and hit counts."""
from pathlib import Path
import subprocess,sys,os,json,numpy as np
from seven19_triple_loss_input import run as geometry_input
P=Path(__file__).resolve().parent
def verify(dr,tys='PY',tags=('T14',),reuse=None):
 dr=Path(dr).resolve();dr.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(a):subprocess.run(list(map(str,a)),cwd=dr,env=env,check=True)
 def comp(name,src):
  ex=dr/name;run(['c++','-std=c++17','-O3',P/src,'-o',ex]);return ex
 from four15_real_templates import F
 tr=dr/'all-traces4';tr.write_text(''.join(str(h>>1)+'\n'for h in F if h))
 if reuse is None:
  from seven19_five_graph_replay import run as common
  common(dr,[]);tab=dr/'walsh-q';sp=dr/'p5spectra';cat=dr/'c4';run([sys.executable,P/'four16_highcut_catalog.py',cat]);cat=cat/'catalog';arc=comp('orient','seven19_fourteen_geometry.cpp')
 else:
  w=Path(reuse);tab=w.parent/'base/walsh-q';sp=w.parent/'p5';cat=w.parent/'fourhi/catalog'
 raw=comp('four-enumerate','four16_all_models.cpp');ex=comp('survivor-cold','seven19_survivor_verify.cpp')
 for ty in tys:
  if reuse is None:
   si=dr/f'canonical-{ty}';geometry_input(ty,tab,sp,si);atlas=dr/f'{ty}.atlas';run([arc,si,atlas])
  else:atlas=w/f'{ty}16.bin'
  for tag in tags:
   c=int(tag[1:]);f=dr/f'{tag}-raw';run([raw,tr,cat,f,c]);q=dr/f'{tag}.npy';run([sys.executable,P/'seven19_folds_fulltemplates.py',f,q,c]);L=np.load(q).astype('<u2');assert L.shape==(3079 if c==14 else 171543 if c==13 else L.shape[0],14);arr=dr/f'{tag}.u16';cert=json.loads((P/f'certificate_examples/seven19_survivor_{ty}_{tag}.json').read_text());extra=[]
   if isinstance(cert,dict):
    yc=cert['prices'];sf=dr/f'{ty}{tag}.scope';assert len(yc)==len(cert['scopes']);sf.write_text(''.join(str(len(g))+' '+' '.join(map(str,g))+'\n'for g in cert['scopes']));extra=[sf]
   else:yc=cert
   if tag=='T13':
    from seven19_survivor_tail import check
    tail=json.loads((P/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json').read_text());stage=dr/'joint'/ 'run';stage.mkdir(parents=True,exist_ok=True);(stage.parent/'base').mkdir(exist_ok=True)
    for a,b in [(tab,stage.parent/'base'/'walsh-q'),(sp,stage.parent/'p5'),(atlas,stage/f'{ty}16.bin'),(q,stage/'T13.npy')]:
     if not b.exists():b.symlink_to(a.resolve())
    check(ty,stage,tail);L=np.delete(L,sorted(map(int,tail['templates'])),axis=0)
   L.tofile(arr);Y=np.zeros((len(yc),142),dtype=np.int64)
   for j,r in enumerate(yc):
    for i,v in r:assert Y[j,i]==0 and v>0;Y[j,i]=v
   pf=dr/f'{ty}{tag}.y';pf.write_text(str(len(yc))+'\n'+'\n'.join(' '.join(map(str,r))for r in Y)+'\n');run([ex,ty,arr,pf,atlas,len(L),*extra])
  if reuse is None:atlas.unlink() # The validated atlas is purely an intermediate; bounded scratch during a multi-graph replay.
if __name__=='__main__':verify(sys.argv[1],sys.argv[2]if len(sys.argv)>2 else'PY',sys.argv[3].split(',')if len(sys.argv)>3 else['T14'],sys.argv[4]if len(sys.argv)>4 else None)

~~~~~~


<a id="item-9849263041a9"></a>

### astra_max_plane/seven19_survivor_scope.py

~~~~~~py
"""Restrict each geometric price to the projected roles genuinely needed by a deterministic assigned partition. An independent checker can ignore price/role cross-entries outside these scopes, without granting any such maxima a spurious small value."""
import numpy as np,json
from pathlib import Path
import sys
def go(ty,dr):
 r=Path(dr);p=Path(__file__).resolve().parent/'certificate_examples';q=p/f'seven19_survivor_{ty}_T13.json';Y=json.loads(q.read_text());Y=Y['prices']if isinstance(Y,dict)else Y;a=np.load(r/f'{ty}-T13-assignprice.npz');ww=a['w'];lookup={s.tobytes():i for i,s in enumerate(ww)};li=np.load(r/'T13.npy');inv=np.zeros(65536,dtype='H');inv[a['r']]=np.arange(len(a['r']));L=inv[li];W=a['m'];C=a['t'];alive=np.arange(len(L));s=[];tail=set(map(int,json.loads((p/f'seven19_survivor_{ty}_T13_tail.json').read_text())['templates']));M=np.memmap(r/f'{ty}16.bin',mode='r',dtype=[('mask','<u8',2),('base','<u2'),('flag','<u2')]);count=np.bincount(M['base'],minlength=65536);cost=0
 for row in Y:
  y=np.zeros(142,dtype='i');u,v=zip(*row);y[list(u)]=v;j=lookup[y.tobytes()];ok=C[j]>W[j,L[alive]].sum(axis=1);scope=np.unique(li[alive[ok]]).tolist();assert scope;s.append(scope);alive=alive[~ok];cost+=count[scope].sum()
 assert set(alive)==tail;print('real price and row work',cost,'instead of',len(Y)*count[np.unique(li)].sum(),'after scope partition',len(Y),'prices',len(tail),'terminal sets',flush=True);q.write_text(json.dumps({'prices':Y,'scopes':s},separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-5dcfed46c1aa"></a>

### astra_max_plane/seven19_survivor_tail.py

~~~~~~py
"""Integer verification of the last few projected templates conditional on all 6,414 original Walsh multiplicity profiles. For a bipartite assignment chosen numerically, keep it ONLY if signed integer potentials certify its maximum exactly. Hall is tested by finite type subsets rather than a numerical solver."""
from pathlib import Path
import numpy as np,sys,json,itertools
from scipy.optimize import linear_sum_assignment
from seven19_survivor_pairtree import loadpair
from seven19_orbit_proof import test
def hall(a,m,G,occ):
 # Hall tightest when all identical copies in a chosen group participate.
 z=G[a]
 if not np.all(z.any(axis=0))or not np.all(z.any(axis=1)):return False
 for ss in range(1,(1<<len(a))-1):
  ids=[j for j in range(len(a))if ss>>j&1];count=int(np.sum(m[ids]));ub=int(occ[z[ids].any(axis=0)].sum())
  if count>ub:return False
 return True
def maxpaid(K):
 # int64 dual builds difference constraints on matched columns; scorer is never trusted without both primal value and a separately verified dual.
 a,p=linear_sum_assignment(K,maximize=True);assert np.array_equal(a,np.arange(len(K)));d=K[np.arange(len(K)),p];u=np.zeros(len(K),dtype=np.int64);A=K.astype(np.int64)-d[:,None];
 for it in range(len(K)+1):
  z=np.maximum(u,(u[p,None]+A).max(axis=0))
  if np.array_equal(u,z):break
  u=z
 alpha=d-u[p];assert np.all(alpha[:,None]+u[None,:]>=K)and int(alpha.sum()+u.sum())==int(d.sum());return int(d.sum())
def make(ty,dr):
 r=Path(dr);out=r/f'{ty}-T13-pairtrees';claim={};S=r/f'{ty}-T13-contingency';allY=json.loads if False else [json.load(open(f))for f in sorted((r/f'{ty}-T13-prices').glob('y*.json'))];Y=[];lookup={}
 for f in sorted(S.glob('*.json')):
  d=json.loads(f.read_text());ii=d['template'];tails={};correct=True
  for k in d['remaining']:
   a=out/f'{ii}-{k}.json'
   if not a.exists()or json.loads(a.read_text())['st']!='NO':correct=False;break
   tails[str(k)]=json.loads(a.read_text())['tree']
  if not correct:continue
  ys=[]
  for i,n in d['prices']:
   if i not in lookup:lookup[i]=len(Y);Y.append([[j,w]for j,w in enumerate(allY[i])if w])
   ys.append(lookup[i])
  claim[str(ii)]=[ys,tails]
 return {'prices':Y,'templates':claim}
def check(ty,dr,doc):
 r=Path(dr);Y=np.zeros((len(doc['prices']),142),dtype=np.int64)
 for j,p in enumerate(doc['prices']):
  for i,w in p:assert w>0 and Y[j,i]==0;Y[j,i]=w
 for tt,(yids,trees)in doc['templates'].items():
  t=int(tt);F,cnt,ids,R,D,ss,X,pr=loadpair(ty,r,t);cu=np.repeat(np.arange(len(F)),cnt);G=np.searchsorted(F,R['base']);n=max(max(i for i,v in q)for q in pr)+1;allow=np.zeros((n,len(F)),dtype=bool);allow[ss,G]=True;openq=[]
  for i,q in enumerate(pr):
   a,m=map(np.array,zip(*q))
   if hall(a,m,allow,cnt):openq.append(i)
  n0=len(openq)
  for yi in yids:
   y=Y[yi];val=X@y;mx=np.full((n,len(F)),-100000000,dtype=np.int64);np.maximum.at(mx,(ss,G),val);rhs=int(y@D);keep=[]
   for k in openq:
    aa,ww=map(np.array,zip(*pr[k]));b=mx[aa];ub=min(int(ww@b.max(axis=1)),int(cnt@b.max(axis=0)))
    if ub>=rhs:ub=maxpaid(mx[np.repeat(aa,ww)][:,cu])
    if ub>=rhs:keep.append(k)
   openq=keep
  assert set(openq)==set(map(int,trees)),(t,len(openq),len(trees))
  nt=0
  for i in openq:
   a,q=map(np.array,zip(*pr[i]));Z=(ss[:,None]==a[None,:]).astype(np.int8);ok=Z.sum(axis=1)>0;v=np.c_[X,Z,-Z];M={str(int(h)):v[(R['base']==h)&ok]for h in F};J=dict(options=M,target=np.r_[D,q,-q].tolist(),profiles=[([],list(zip(F.tolist(),cnt.tolist())))],layers=[]);nt+=test(J,0,trees[str(i)])
  print('PASS exact Hall / dual-certified bipartite role pricing / native integer leaves',ty,t,6414,'->',n0,'->',len(openq),'->0, strict integer leaf nodes',nt,flush=True)
if __name__=='__main__':
 ty,r=sys.argv[1:3];doc=make(ty,r);check(ty,r,doc);pth=Path(__file__).resolve().parent/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json';pth.write_text(json.dumps(doc,separators=(',',':')));print('verified terminal templates',len(doc['templates']),flush=True)

~~~~~~


<a id="item-d72d1b2de691"></a>

### astra_max_plane/seven19_survivor_verify.cpp

~~~~~~cpp
// Independent checker on the generated labelled atlas. Recomputes every single/double true-cut from the *incidence* cardinality on that actual subcube, NOT from integer coefficients. Recomputes the 4D incidence mask, then all role-specific nonnegative integer maximum payoffs. Packed chart records are only temporary.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <set>
#include <numeric>
#include <climits>
using namespace std;using U=uint64_t;using E=array<int,2>;struct __attribute__((packed)) D{U lo,hi;uint16_t base,flags;};struct B{U lo,hi;};struct Price{int t=0;int lut[16][256]{},fees[32768]{};vector<int>max;};bool eq(int s,E e){return ((s>>e[0]^s>>e[1])&1)==0;}
int main(int ac,char**av){assert(ac>=6);bool p=string(av[1])=="P";vector<E>G={{0,1},{2,3},{4,5},{0,2},{p?3:2,4}};ifstream tf(av[2],ios::binary),yf(av[3]),in(av[4],ios::binary);int nt=atoi(av[5]);char dummy;vector<array<uint16_t,14>>L(nt);tf.read((char*)L.data(),28*nt);assert(tf&&!tf.read(&dummy,1));array<int,65536>ids;ids.fill(-1);int nr=0,K;for(auto&t:L)for(auto&i:t){int h=i;if(ids[h]<0)ids[h]=nr++;i=ids[h];}yf>>K;vector<Price>W(K);vector<vector<int>> need(nr);vector<vector<char>> have(K,vector<char>(nr));bool scoped=ac>6;ifstream sc;if(scoped)sc.open(av[6]);for(int j=0;j<K;j++){int a=nr;if(scoped)sc>>a;for(int u=0;u<a;u++){int z=u;if(scoped){sc>>z;z=ids[z];}assert(z>=0&&z<nr&&!have[j][z]);have[j][z]=1;need[z].push_back(j);}}array<int,142>req{};for(int s=1;s<128;s++){req[s-1]=7;for(auto e:G)req[s-1]-=!eq(s,e);}for(int i=127;i<142;i++)req[i]=(i<132?3:4);
 for(auto&w:W){array<int,142>y{};for(int&i:y){yf>>i;assert(i>=0&&i<4000000);}w.t=inner_product(y.begin(),y.end(),req.begin(),0);w.max.assign(nr,-100000000);for(int j=0;j<16;j++)for(int b=1;b<256;b++){int s=8*j+__builtin_ctz(b);w.lut[j][b]=w.lut[j][b&(b-1)]+(s?y[s-1]:0);}for(int t=1;t<32768;t++)w.fees[t]=w.fees[t&(t-1)]+y[127+__builtin_ctz(t)];}
 array<B,15>fold{};for(int s=1;s<128;s++){bool e[5];for(int j=0;j<5;j++)e[j]=eq(s,G[j]);auto set=[&](int j){if(s<64)fold[j].lo|=1ULL<<s;else fold[j].hi|=1ULL<<(s-64);};for(int j=0;j<5;j++)if(e[j])set(j);int k=5;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++,k++)if(e[i]&&e[j])set(k);}
 array<int,16>lift{};for(int s=0;s<16;s++){int t=(s&8)?64:0;for(int j=0;j<3;j++)if(s>>j&1)t|=3<<(2*j);lift[s]=t;}D d{};long long N=0;constexpr int size=4096;array<D,size>buf{};for(;;){in.read((char*)buf.data(),size*sizeof(D));int cnt=in.gcount()/sizeof(D);if(!cnt)break;for(int j=0;j<cnt;j++){d=buf[j];uint16_t h=0,f=0;for(int s=1;s<16;s++){int r=lift[s];if((r<64?d.lo>>r:d.hi>>(r-64))&1)h|=1<<s;}assert(h==d.base&&h);int k=ids[h];N++;if(k<0)continue;for(int t=0;t<15;t++){int n=__builtin_popcountll(d.lo&fold[t].lo)+__builtin_popcountll(d.hi&fold[t].hi);int mx=t<5?32:16;assert(n<=mx);if(n==mx)f|=1<<t;}assert(f==d.flags);unsigned char m[16];for(int i=0;i<8;i++){m[i]=(d.lo>>(8*i))&255;m[i+8]=(d.hi>>(8*i))&255;}for(int wi:need[k]){auto&w=W[wi];int a=w.fees[f];for(int u=0;u<16;u++)a+=w.lut[u][m[u]];w.max[k]=max(w.max[k],a);}}}
 assert(N==(p?7855354:7875982));int least=INT_MAX;for(auto&t:L){int g=INT_MIN;for(int wi:need[t[0]]){auto&w=W[wi];long long a=w.t;bool ok=true;for(auto i:t){if(!have[wi][i]){ok=false;break;}a-=w.max[i];}if(ok)g=max(g,int(min<long long>(INT_MAX,a)));}least=min(g,least);}cout<<"native "<<(p?"P6":"Y221")<<" 4D matched survivor atlas "<<N<<" role ids "<<nr<<" templates "<<nt<<" prices "<<K<<" minimum strict integer gap "<<least<<endl;assert(least>0);}

~~~~~~


<a id="item-165ee1c157c5"></a>

### astra_max_plane/seven19_target_cases.py

~~~~~~py
"""Solve selected original signature numbers using their local marked geometry. Write every successful new negative tree under a separate path, avoiding any race with other coarser price passes."""
from pathlib import Path
import json,sys,time
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
def run(D,od,sec,other=()):
 D=Path(D);J=get(D/'deep.json');orig=json.loads((D/'ids').read_text());od=Path(od);od.mkdir(exist_ok=True,parents=True);others=[]
 for f in [str(D),*other]:
  p=Path(f);ii=json.loads((p/'ids').read_text());others.append((p/'cases',{o:k for k,o in enumerate(ii)}))
 for k,o in enumerate(orig):
  if any((p/f'case{m[o]:04d}.json').exists()and json.loads((p/f'case{m[o]:04d}.json').read_text())['st']=='NO' for p,m in others if o in m):continue
  x=solve(J,k,time.monotonic()+sec)
  if x['st']=='NO':(od/f'case{k:04d}.json').write_text(json.dumps(x,separators=(',',':')))
  print(o,k,x['st'],x.get('nodes'),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],float(sys.argv[3]),sys.argv[4:])

~~~~~~


<a id="item-deda3a9898dc"></a>

### astra_max_plane/seven19_threecut_replay.py

~~~~~~py
"""Three-cut branch for f(7,7), complete native eight-label tower for each of the four three-edge graph isomorphism types. Only use a branch as closed when all 51 output files are NO (no cap-open); a planted YES is replayed geometrically."""
from pathlib import Path
import os,subprocess,sys,numpy as np
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w,graphs):
 w.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');env.pop('SEVEN_CHAIN_STOP',None)
 def exe(q,src):
  ex=w/q
  if not ex.exists()or not ex.stat().st_size or ex.stat().st_mtime<src.stat().st_mtime:
   sp=w/(q+'.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));subprocess.run(['c++','-std=c++17','-O2',sp,'-o',ex],check=True)
  return ex
 def cmd(args,fd=None):return subprocess.run(list(map(str,args)),cwd=w,env=env,stdout=fd,check=True)
 catalog=P/'seven_augmented_orbits.tsv';cmd([exe('cramer',P/'seven19_cramer_catalog.cpp'),catalog]);charge=w/'charge';env['SEVEN_CHARGE_PATH']=str(charge)
 if not charge.exists():
  with charge.open('w')as f:cmd([exe('chargeexe',P/'seven_projected_charge.cpp'),catalog,S/'classes.txt'],f)
 tbl=w/'tables';pr=w/'spectra'
 if not tbl.exists():cmd([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with pr.open('w')as f:cmd([exe('walsh',P/'seven19_walsh_fast.cpp'),'3',tbl],f)
 assert len(pr.read_text().splitlines())==51
 raw=w/'fast-source.cpp';cmd([sys.executable,P/'seven19_chain_fast.py',raw]);ex=exe('chain',raw);env['SEVEN_CHAIN_EXE']=str(ex)
 packs=w/'packs';gs=graphs or [5373952,184549376,201588736,218103808]
 for g in gs:
  cmd([sys.executable,P/'seven19_p3_packs.py',g,tbl,pr,packs])
  # Genuine positive control on all 127 native points, synthetic demands determined by a planted multiset of actual normals. The cut/transfer conditions in the target are not imposed on this artificial test.
  J=np.load(packs/'type00'/f'g{g}.npz');q=np.asarray(J['v'][:25]);X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);A=X@q[:,1:].T==q[:,0];ns=min(5,len(q));D=A[:,:ns].sum(axis=1);test=w/'test';keys=sorted({(int(v[0]),*sorted(map(int,v[1:])))for v in q})
  with test.open('w')as fd:
   print(g,ns,len(q),0,len(keys),file=fd);print(*range(8),file=fd);print(*D,file=fd);print('',file=fd);print(*[-1]*len(keys),file=fd)
   for i,v in enumerate(q):
    m=sum(1<<j for j,b in enumerate(A[:,i])if b);print(i,1,keys.index((int(v[0]),*sorted(map(int,v[1:])))),*v,m%(1<<64),m>>64,file=fd)
  z=subprocess.run([ex,test,'900000','50000000'],capture_output=True,text=True,env=env,check=True);ids=list(map(int,next(l for l in z.stdout.splitlines()if l.startswith('YES ')).split()[1:]));assert len(ids)==ns and len(set(ids))==ns and min(A[:,ids].sum(axis=1)-D)>=0
  # An existing certificate directory is safe only when independently trusted; fresh default requested in proof text.
  dst=w/('result-'+str(g));cmd([sys.executable,P/'seven19_native_typed.py',packs,dst,g,'50000000']);fs=list(dst.glob('type*.log'));assert len(fs)==51
  for f in fs:assert 'NO'in f.read_text().split()and 'OPEN'not in f.read_text().split()and'YES'not in f.read_text().split(),f
  print('PASS complete real native graph',g,51,'strata',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]).resolve(),list(map(int,sys.argv[2:])))

~~~~~~


<a id="item-efe1a6e2fa58"></a>

### astra_max_plane/seven19_trigger_breakpoints.py

~~~~~~py
"""Second exact physical source realization: for each first edge and each of its 21 possible target cuts solve the one-parameter affine system over R, collect all subset-sum breakpoints algebraically, and compare the entire resulting 127-point list with input. No table of special values of the split coefficient is assumed."""
from itertools import combinations
from pathlib import Path
import sys
def test(g,folder=None):
 E=list(combinations(range(8),2));G=[q for i,q in enumerate(E)if g>>i&1];cut=lambda i,j:sum(1<<s for s in range(1,128)if (s>>i^s>>j)&1);univ=(1<<128)-2;ctr={cut(*e)for e in E};charts=[];forbid=set();Q=set()
 for e in G:
  a,b=e;sl=univ^cut(a,b);rep=[i for i in range(8)if i not in e]+[a];red={i:j for j,i in enumerate(rep)};red[b]=6;old={tuple(sorted((red[i],red[j])))for i,j in G if (i,j)!=e};rs={}
  for u,v in combinations(range(7),2):
   cs=cut(rep[u],rep[v])&sl;rs[(u,v)]=cs
   if (u,v)in old or any(tuple(sorted((u,h)))in old and tuple(sorted((v,h)))in old for h in range(7)if h not in(u,v)):forbid.add(sl^cs)
   outside=[int(i in(u,v)) for i in range(6)];c=int(6 in(u,v));constant=0;breaks={}
   for s in range(1,128):
    i=s>>a&1;j=s>>b&1;base=sum((s>>z&1)*x for z,x in zip(rep,outside))+j*c;coef=i-j
    if not coef:
     if base==1:constant|=1<<s
    else:
     t=(1-base)*coef;breaks[t]=breaks.get(t,0)|1<<s
   Q.add(constant)
   for h in breaks.values():Q.add(h|constant)
  charts.append((sl,rs))
 for (x,_),(y,_)in combinations(charts,2):forbid.add(x&y)
 src=sorted(h for h in Q if h not in ctr and all(h&f for f in forbid));single=double=0
 for h in src:
  ctrig=sum((h&sl)in rs.values()for sl,rs in charts);assert ctrig in (1,2)
  single+=ctrig==1;double+=ctrig==2
 if folder:
  fn=Path(folder);f=fn.read_text().splitlines();n=int(f[0].split()[2]);old=[]
  for row in f[2:2+n]:
   a,b,*_=map(int,row.split());old.append(a+(b<<64))
  assert old==src
 print('independent all real split breakpoints',g,len(src),single,double,flush=True)
if __name__=='__main__':test(int(sys.argv[1]),sys.argv[2]if len(sys.argv)>2 else None)

~~~~~~


<a id="item-2b33feff1bda"></a>

### astra_max_plane/seven19_trigger_sources.py

~~~~~~py
"""Chart-free enumeration of the finite attainable actual traces which, upon identifying at least one given genuine edge, become a genuine folded cut. Includes singular/nonmaximal shadows. Each new row has 2-tuple [u,1-u] plus an outside 1, or [u,-u] plus two outside 1's; only u in {-1,0,1,2} can alter its trace from generic, after d=1 scaling."""
from itertools import permutations,combinations
from pathlib import Path
import numpy as np,sys,json
from seven19_graph_transfer import forbidden_fold
E=list(combinations(range(8),2));E7=list(combinations(range(7),2));pts=list(range(1,128));X=np.array([[s>>i&1 for i in range(8)]for s in pts],dtype=np.int16)
def gen(gs):
 m=sum(1<<E.index(e)for e in gs);forb=forbidden_fold(m);true_masks={sum(1<<s for s in pts if (s>>i^s>>j)&1)for i,j in E};F=[];old=[];cuts=[];cs=[];ps=[]
 for a,b in gs:
  diag=sum(1<<s for s in pts if (s>>a^s>>b)&1==0);F.append(diag);blocks=[(i,)for i in range(8)if i not in(a,b)]+[(a,b)];mp={v:j for j,bl in enumerate(blocks)for v in bl};ed={tuple(sorted((mp[i],mp[j])))for i,j in gs if(a,b)!=(i,j)};old.append(sum(1<<E7.index(e)for e in ed));C={diag&sum(1<<s for s in pts if(s>>blocks[i][0]^s>>blocks[j][0])&1):k for k,(i,j)in enumerate(E7)};cuts.append(C)
 for d1,d2 in combinations(F,2):forb.append(d1&d2)
 R={}
 for a,b in gs:
  O=sorted(set(range(8))-{a,b})
  for num in(1,2):
   for extra in combinations(O,num):
    for u in(-2,-1,0,1,2,3,4,6): # d=2; half/some generic integers plus exceptional ±1,0,1,2 as ratios
     y=[0]*8;y[a]=u;y[b]=(2 if num==1 else 0)-u
     for j in extra:y[j]=2
     H=sum(1<<s for s in pts if sum(y[i]for i in range(7)if s>>i&1)==2)
     if H in true_masks or any(not(H&f)for f in forb):continue
     v=[c.get(H&h,-1)for c,h in zip(cuts,F)];assert any(k>=0 for k in v);R[H]=(tuple(v),tuple(y))
 return old,R
def main(ids):
 for id in ids:
  m=int(id);gs=[e for j,e in enumerate(E)if m>>j&1];old,R=gen(gs);N=len(R);A=list(R.items());grp={}
  for h,(v,a) in A:
   k=sum(1<<j for j,q in enumerate(v)if q>=0);grp.setdefault(k,[]).append((h,v))
  print('graph',m,'all',N,'two+',sum(len(v)for k,v in grp.items()if k.bit_count()>=2),'all nonempty trigger patterns',dict(sorted((k,len(v))for k,v in grp.items())),flush=True)
if __name__=='__main__':main(sys.argv[1:])

~~~~~~


<a id="item-bbb65bf02b58"></a>

### astra_max_plane/seven19_triple_loss_anyhole.cpp

~~~~~~cpp
// For the *one* missing 4D row, allow every maximal ordinary noncut replacement, regardless of its 4D shadow. Delete all its diagonal points again. This orbit-dominating relaxation preserves all original hits of a vanisher. No multi-generation data required.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct Price{array<array<int,256>,16>s{};int off[2];int mx=-1;V a;int d=0,sig=0;B mask{};};
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),r(av[2]);ofstream o(av[3]);int n,nf,x,y,z,t,K;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;r>>K;vector<Price>Y(K);B diag{};for(int m=0;m<128;m++)if(!((m^(m>>1))&21)){if(m<64)diag.a|=1ULL<<m;else diag.b|=1ULL<<(m-64);}
 for(auto&p:Y){int w[132];for(int &v:w)r>>v;for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);p.s[i][m]=p.s[i][m&(m-1)]+(j?w[j-1]:0);}p.off[0]=w[130];p.off[1]=w[131];} long long nn=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;nn++;b.a&=~diag.a;b.b&=~diag.b;uint8_t M[16];for(int i=0;i<8;i++){M[i]=(b.a>>(8*i))&255;M[8+i]=(b.b>>(8*i))&255;}int o0=trigger(a,d,x,y),o1=trigger(a,d,z,t);
 for(auto&p:Y){int val=p.off[0]*o0+p.off[1]*o1;for(int i=0;i<16;i++)val+=p.s[i][M[i]];if(val>p.mx)p.mx=val,p.mask=b,p.a=a,p.d=d,p.sig=sig;}
 }while(next_permutation(a.begin(),a.end()));}for(auto&p:Y){o<<p.mx<<' '<<p.sig<<' '<<p.d;for(auto v:p.a)o<<' '<<v;o<<' '<<p.mask.a<<' '<<p.mask.b<<'\n';}cerr<<"all raw maximal sources permitted for virtual vanisher: "<<nn<<" x "<<K<<" exact prices\n";}

~~~~~~


<a id="item-294e327d1caa"></a>

### astra_max_plane/seven19_triple_loss_compress.py

~~~~~~py
"""Select a small set cover among exact integer prices found by any method; the independent cold verifier recalculates all upper bounds without using search logs."""
from seven19_triple_loss_lift import *
import ctypes,json
def go(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));best[0]=row[0];Z.append(d@y-best[L].astype('int64').sum(axis=1))
 Z=np.array(Z);ok=Z>0;t=np.ones(180,dtype=bool);sel=[]
 while np.any(t):
  i=np.argmax(ok@t.astype(int));assert np.any(ok[i]&t),(ty,int(t.sum()));sel.append(int(i));t&=~ok[i]
 Y=ys[sel];p=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}.json';p.write_text(json.dumps([[[j,int(y[j])]for j in range(132)if y[j]]for y in Y],separators=(',',':')));print('set cover',ty,len(ys),'->',len(Y),'margin',np.min(Z[sel].max(axis=0)))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-55dde18abda2"></a>

### astra_max_plane/seven19_triple_loss_geometry.cpp

~~~~~~cpp
// Independently enumerate the possible 7D noncut sheets for an extra vanisher on the 3x2 matching (01)(23)(45); (6),(7) single. File input is the verified unordered 7D Cramer normals of all profiles, plus explicit positive-hitting masks. Raw masks use bit s (not s-1).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;using U=uint64_t;using V=array<int,8>;using S=array<int,5>;
struct B{U a,b;};struct D{U a,b;int32_t sig,base,trig,off;int16_t v[9];int16_t pad[3];};static_assert(sizeof(D)==56);
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf,x,y,z,t;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;int viable[4]={},cnt=0,ori=0;long long probed=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{probed++;int k=0,h=-1;for(int p=0;p<3;p++)if(trigger(a,d,2*p,2*p+1)){k++;h=p;}assert(k<=1);S s={a[0]+a[1],a[2]+a[3],a[4]+a[5],a[6],a[7]};int C=0,eq=0,ze=0,nn=0,pp=0;for(auto u:s)eq+=u==d,ze+=u==0,nn+=u==-d,pp+=u==-2*d;
 if(eq==2&&ze==3){if(k!=1)continue;C=1;}else if(eq==3&&ze==1&&nn==1){if(k)continue;C=2;}else if(eq==4&&pp==1){if(k)continue;C=3;}else if(k)continue;
 int sb=0;for(int m=1;m<16;m++){int v=0;for(int i=0;i<4;i++)if(m>>i&1)v+=s[i];if(v==d)sb|=1<<m;}if(!C&&sb)continue;
 int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;viable[C]++;int off=trigger(a,d,x,y)+2*trigger(a,d,z,t);D w{};w.a=b.a;w.b=b.b;w.sig=sig;w.base=sb;w.trig=h;w.off=off;w.v[0]=d;for(int i=0;i<8;i++)w.v[1+i]=a[i];o.write((char*)&w,sizeof(w));}while(next_permutation(a.begin(),a.end()));}
 cerr<<"orientations "<<probed<<" retained empty/cut/A/P:";for(int i:viable)cerr<<' '<<i;cerr<<endl;}

~~~~~~


<a id="item-d9d0093bd0f8"></a>

### astra_max_plane/seven19_triple_loss_input.py

~~~~~~py
from pathlib import Path
from itertools import combinations
from seven19_graph_transfer import forbidden_fold
import sys
def run(kind,base,fs,output):
 from seven19_layers import signatures
 a=(0,2);b=(3,4)if kind=='P'else(2,4);E=[(0,1),(2,3),(4,5),a,b];g=sum(1<<list(combinations(range(8),2)).index(e)for e in E);F=set(forbidden_fold(g))
 for e1,e2 in combinations(E,2):
  F.add(sum(1<<s for s in range(1,128)if all((s>>a^s>>b)&1==0 for a,b in(e1,e2))))
 T=[tuple(map(int,l.split()[:4]))for l in Path(base).read_text().splitlines()];A=signatures();ids=sorted({int(z.split(':')[0])for l in Path(fs).read_text().splitlines()for z in l.split('|')[1].split()});L=[(i,*v)for i in ids for v in A[T[i]]];assert len(L)==1490
 with Path(output).open('w')as f:
  print(len(L),len(F),*a,*b,file=f)
  for q in sorted(F):print(q%(1<<64),q>>64,file=f)
  for v in L:print(*v,file=f)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-4450071bdbf3"></a>

### astra_max_plane/seven19_triple_loss_last4.py

~~~~~~py
"""Specific fixed singleton-parity subcase. No need to pay for a globally full-rank 7D vanisher when it is already certified separately. Optimistically allow ANY six-cube maximal clipped trace; other 13 noncuts retain their exact four-base roles."""
from seven19_triple_loss_lift import *
from seven19_triple_loss_singletonfiber import build
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import ctypes,json
def run(dr):
 dr=Path(dr);ty='Y';R0=atlas(dr/f'{ty}.bin');R=np.array(R0[R0['base']!=0]);L=np.array(templates());l=L[:,1:];assert np.all(L[:,0]==0);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);h,b,g=build();h=np.unique(h&~b);x0=np.unpackbits(h.copy().view('u1').reshape(-1,8),axis=1,bitorder='little')[:,1:].copy();s0=np.arange(1,128,dtype='i');edges=[(0,1),(2,3),(4,5),(0,2),(2,4)];d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in edges),[3]*5];n=len(R);v0=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];v=np.c_[v0,*[(R['trig']==j)for j in range(3)],R['off']&1,R['off']>>1];K0=R['base'];pool=set(np.where(R['trig']>=0)[0]);H=set();Y=[];done=set();Foc=[24,26,132,133]
 def sep(y):
  K.price(P(R),len(R),P(y),P(best),P(ix));mx=x0@y[:63];hp=int(np.argmax(mx));H.add(hp);pool.update(map(int,ix[best>=0]));best[0]=int(mx[hp]);return d@y-best[L].astype('int64').sum(axis=1)
 sep(np.ones(132,dtype='i'))
 for t in Foc:
  if t in done:continue
  F,qq=np.unique(L[t],return_counts=True);look={w:i for i,w in enumerate(F)}
  for it in range(150):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(K0[ids],F)];hh=np.array(sorted(H));xx=np.r_[v[ids],np.pad(x0[hh],[(0,0),(0,69)])];G=np.array([look[s]for s in K0[ids]]+[look[0]]*len(hh));eq=np.c_[(G[:,None]==np.arange(len(F))).T,np.zeros(len(F))];au=np.c_[-xx.T,-np.ones(132)];o=linprog(np.r_[np.zeros(len(G)),1.],A_ub=csc_matrix(au),b_ub=-d,A_eq=csc_matrix(eq),b_eq=qq,bounds=(0,None),method='highs',options={'presolve':True});assert o.success
   if o.fun<1e-8:print('relaxed full sixcube clipped feasible',t,it,flush=True);break
   y=np.maximum(0,np.rint(-o.ineqlin.marginals*2e6)).astype('i');m=sep(y);hits=np.where(m>0)[0];new=set(Foc)&set(hits)-done
   if new:Y.append(y.tolist());done|=new;print('special trace sixcube certified',new,'incl margin',min(m[list(new)]),flush=True)
   if t in done:break
 print('completed',sorted(done),flush=True);pth=Path(__file__).resolve().parent/'certificate_examples/seven19_triple_loss_Y_slice.json';pth.write_text(json.dumps([[[i,v]for i,v in enumerate(z)if v]for z in Y],separators=(',',':')))
if __name__=='__main__':run(sys.argv[1])

~~~~~~


<a id="item-1ec4081b1159"></a>

### astra_max_plane/seven19_triple_loss_lift.py

~~~~~~py
"""Primitive four-base generators and raw seven-dimensional lifts, with no affine re-fit across contractions. Can extract all 180 honest templates before testing the original 127 points."""
from pathlib import Path
import itertools,math,sys,collections,numpy as np
from four15_real_templates import run,E,V,C
from functools import cache
from collections import Counter,defaultdict
dt=np.dtype([('mask','<u8',2),('sig','<i4'),('base','<i4'),('trig','<i4'),('off','<i4'),('v','<i2',9),('pad','<i2',3)])
def atlas(path):return np.memmap(path,dtype=dt,mode='r')
@cache
def templates():
 U=run()
 def permute(h,p):
  t=0
  for s in V:
   if h>>s&1:
    y=sum(1<<p[i]for i in range(5)if s>>i&1);t|=1<<min(y,31^y)
  return t
 allfull=set()
 for p in itertools.permutations(range(5)):
  z=sorted(abs(x)for x in [permute(h,p)for h in C]+[permute(C[0],p)])
  for L in U:allfull.add(tuple(z+sorted(permute(h,p)for h in L)))
 assert len(allfull)==180;fixed=Counter(C[E.index(e)]for e in[(0,1),(1,2)]);part=[]
 for full in sorted(allfull):
  q=Counter(full);q.subtract(fixed);q[0]=1;assert all(v>=0 for v in q.values())and sum(q.values())==14;part.append(tuple(sorted(x for x,h in q.items()for j in range(h))))
 return tuple(part)
def simple(aa):
 B=defaultdict(list)
 for j in np.where(aa['trig']>=0)[0]:
  x=aa[j];B[x['base']].append((int(x['trig']),tuple(map(int,x['v']))))
 O=set()
 for L in templates():
  u=tuple(h for h in L if h in C);assert len(u)==9;O.add(u)
 print('template edge demands',len(O),'cut options',[(e,len(B[h]))for e,h in zip(E,C)]);print('native edge total assignments',[(str({E[C.index(h)]:m for h,m in Counter(u).items()if m>1}),math.prod(math.comb(len(B[h])+m-1,m) for h,m in Counter(u).items()))for u in O])
if __name__=='__main__':simple(atlas(sys.argv[1]))

~~~~~~


<a id="item-83c9022c1e15"></a>

### astra_max_plane/seven19_triple_loss_oracle.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
using namespace std;using U=uint64_t;struct D{U a,b;int32_t sig,base,trig,off;int16_t v[9],pad[3];};static_assert(sizeof(D)==56);
extern "C" int price(D*w,int n,int*pr,int*best,int*ix){int S[16][256]{};for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);S[i][m]=S[i][m&(m-1)]+(j?pr[j-1]:0);}fill(best,best+65536,INT_MIN);for(int i=0;i<n;i++){auto &v=w[i];U a=v.a,b=v.b;int z=S[0][a&255]+ S[1][(a>>8)&255]+ S[2][(a>>16)&255]+ S[3][(a>>24)&255]+ S[4][(a>>32)&255]+ S[5][(a>>40)&255]+ S[6][(a>>48)&255]+ S[7][a>>56]+S[8][b&255]+S[9][(b>>8)&255]+S[10][(b>>16)&255]+S[11][(b>>24)&255]+S[12][(b>>32)&255]+S[13][(b>>40)&255]+S[14][(b>>48)&255]+S[15][b>>56];if(v.trig>=0)z+=pr[127+v.trig];if(v.off&1)z+=pr[130];if(v.off&2)z+=pr[131];if(z>best[v.base])best[v.base]=z,ix[v.base]=i;}return 0;}

~~~~~~


<a id="item-f74c068d4f2c"></a>

### astra_max_plane/seven19_triple_loss_price.py

~~~~~~py
from seven19_triple_loss_lift import *
import ctypes,json,os,time
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def solve(ty,dr,lo=0,hi=180,one=0):
 dr=Path(dr);A=atlas(dr/f'{ty}.bin');L=np.array(templates(),dtype=int);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 def oracle(y):
  y=np.array(y,dtype='i');assert y.shape==(132,) and min(y)>=0 and max(y)*132<1.5e9
  K.price(P(A),len(A),P(y),P(best),P(ix))
 price={}
 hits=0;cache=dr/f'{ty}.cache';out=dr/f'{ty}.priced';out.mkdir(exist_ok=True);pool=set(np.where(A['trig']>=0)[0]);pool.update(json.load(open(cache))if cache.exists()else[])
 Y=[np.array(json.load(open(f)),dtype='i') for f in sorted(out.glob('*.json'))]
 for y in Y:
  oracle(y);pool.update(map(int,ix[best>=0]))
 C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 def vectors(ids):
  R=A[ids];M=np.unpackbits(R['mask'].copy().view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int8);return np.c_[M,*[(R['trig']==j)for j in range(3)],R['off']&1,(R['off']>>1)&1]
 def check(y):
  oracle(y);return d@y-best[L].astype('int64').sum(axis=1)
 done=set()
 for y in Y:done.update(map(int,np.where(check(y)>0)[0]))
 oracle(np.ones(132,dtype='i'));pool.update(map(int,ix[best>=0]));startlen=len(Y)
 for t in range(lo,hi):
  if t in done:continue
  ts=time.monotonic();F,count=np.unique(L[t],return_counts=True);look={s:j for j,s in enumerate(F)}
  for it in range(int(os.environ.get('TRIPLE_IT','125'))):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];X=vectors(ids);G=np.array([look[s] for s in A['base'][ids]]);n=len(G);Q=G[:,None]==np.arange(len(F));aa=np.c_[-X.T,-np.ones(132)];qe=np.c_[Q.T,np.zeros(len(F))];s=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-d,A_eq=csc_matrix(qe),b_eq=count,bounds=(0,None),method='highs',options={'presolve':True})
   if not s.success:print('solver error',s.status,s.message,flush=True);break
   if s.fun<1.e-8:print(t,'fractionally feasible',it,n,time.monotonic()-ts,flush=True);break
   y=np.maximum(0,np.rint(-s.ineqlin.marginals*2e6)).astype('i');gap=check(y);kk=sorted(set(np.where(gap>0)[0])-done);done.update(kk);nr=len(pool);pool.update(map(int,ix[best>=0]))
   if kk:
    (out/f'{len(Y):05d}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));Y.append(y);print('new price',t,it,'fractional price slack',s.fun,'certificates',len(kk),'cumulative',len(done),'min gap',min(gap[kk]),flush=True)
   if t in done:break
   if len(pool)==nr:print('no new appropriate columns',t,it,s.fun,int(gap[t]),flush=True);break
  else:print('iter cap',t,it,n,'primal slack',s.fun,'gap',int(gap[t]),flush=True)
  if t%3==0:cache.write_text(json.dumps(sorted(map(int,pool)),separators=(',',':')))
  if one:break
 cache.write_text(json.dumps(sorted(map(int,pool)),separators=(',',':')));print('exact separated',len(done),'of 180, new prices',len(Y)-startlen,'pool',len(pool),flush=True)
if __name__=='__main__':solve(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))

~~~~~~


<a id="item-7629b065b579"></a>

### astra_max_plane/seven19_triple_loss_rank.py

~~~~~~py
from seven19_triple_loss_lift import *
import ctypes,json,subprocess
def go(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];Z0=[];inte=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));inte.append(int(best[0]));zg=d@y-best[L].astype('int64').sum(axis=1);Z0.append(zg);Z.append(zg-best[0]*0+best[0]-row[0])
 Z=np.array(Z);Z0=np.array(Z0);todo=np.flatnonzero(Z.max(axis=0)<=0);indices=set();
 for j in todo:
  ids=np.flatnonzero(Z0[:,j]>0);score=Z0[ids,j]+0.5*Z[ids,j];indices.update(map(int,ids[np.argsort(-score)[:3]]))
 ids=sorted(indices);print('unseparated raw',len(todo),'rank-specific query',len(ids),flush=True)
 if not ids:return
 fn=dr/f'{ty}-rank';fn.write_text(str(len(ids))+'\n'+'\n'.join(str(inte[i])+' '+' '.join(map(str,ys[i]))for i in ids)+'\n');subprocess.run([dr/'rankhole',dr/f'{ty}.in',fn,fn.with_suffix('.max')],check=True);RR=[list(map(int,s.split()))for s in fn.with_suffix('.max').read_text().splitlines()];X=Z.copy()
 for j,r in zip(ids,RR):X[j]=Z0[j]+inte[j]-r[0]
 print('after exact rank full',int((X.max(axis=0)>0).sum()),'open',np.flatnonzero(X.max(axis=0)<=0).tolist(),flush=True)
 (dr/f'{ty}-rank-res.json').write_text(json.dumps(dict(ids=ids,m=RR,inte=inte),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-83cf439e441e"></a>

### astra_max_plane/seven19_triple_loss_rankfiber.cpp

~~~~~~cpp
// For the *one* missing 4D row, allow every maximal ordinary noncut replacement, regardless of its 4D shadow. Delete all its diagonal points again. This orbit-dominating relaxation preserves all original hits of a vanisher. No multi-generation data required.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct Price{array<array<int,256>,16>s{};int off[2];int mx=-1,gamma=-1,of=0;array<int,128> caps{}; vector<pair<int,int>> top;V a;int d=0,sig=0;B mask{};};
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),r(av[2]);ofstream o(av[3]);int n,nf,x,y,z,t,K;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;r>>K;vector<Price>Y(K);B diag{};for(int m=0;m<128;m++)if(!((m^(m>>1))&21)){if(m<64)diag.a|=1ULL<<m;else diag.b|=1ULL<<(m-64);}
 B coset[128]{}; B gs[128]{}; for(int g=1;g<128;g++)for(int s=1;s<128;s++)if(!__builtin_parity(s&g)){if(s<64)coset[g].a|=1ULL<<s;else coset[g].b|=1ULL<<(s-64);if(g<64)gs[s].a|=1ULL<<g;else gs[s].b|=1ULL<<(g-64);}long long heavy=0,scalar=0; for(auto&p:Y){int w[132];r>>p.mx;p.caps.fill(p.mx);for(int &v:w)r>>v;for(int s=1;s<128;s++)if(w[s-1])p.top.push_back({w[s-1],s});sort(p.top.rbegin(),p.top.rend());for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);p.s[i][m]=p.s[i][m&(m-1)]+(j?w[j-1]:0);}p.off[0]=w[130];p.off[1]=w[131];} long long nn=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;nn++;B orig=b;b.a&=~diag.a;b.b&=~diag.b;uint8_t M[16];for(int i=0;i<8;i++){M[i]=(b.a>>(8*i))&255;M[8+i]=(b.b>>(8*i))&255;}int o0=trigger(a,d,x,y),o1=trigger(a,d,z,t); auto masked=[&](Price const&p,B h){int v=0;for(int i=0;i<8;i++)v+=p.s[i][(h.a>>(8*i))&255]+p.s[8+i][(h.b>>(8*i))&255];return v;};
 for(auto&p:Y){int sc=0;for(int i=0;i<16;i++)sc+=p.s[i][M[i]];
 if(sc+p.off[0]*o0+p.off[1]*o1<=p.mx)continue;
 auto setmax=[&](int v,int gamma,int off,B h){p.caps[gamma]=max(p.caps[gamma],v);};
 for(int h=0;h<2;h++)if(h?o1:o0){int u=h?z:x,v=h?t:y;int vmask=(1<<u)^(1<<v);if(vmask&128)vmask^=128;auto f=coset[vmask];if(!((orig.a&diag.a&f.a)||(orig.b&diag.b&f.b))){B hh={b.a&f.a,b.b&f.b};setmax(masked(p,hh)+p.off[h],vmask,1<<h,hh);}}
 if(sc<=p.mx)continue;heavy++;B eligible{~1ULL,~0ULL};for(auto [wt,s]:p.top){if(wt<=sc-p.mx-1)break;if((s<64?b.a>>s:b.b>>(s-64))&1){eligible.a&=gs[s].a;eligible.b&=gs[s].b;if(!(eligible.a|eligible.b))break;}}
 for(unsigned part=0;part<2;part++)for(U rem=part?eligible.b:eligible.a;rem;rem&=rem-1){int g=part*64+__builtin_ctzll(rem);auto f=coset[g];B h{b.a&f.a,b.b&f.b};scalar++;setmax(masked(p,h),g,0,h);}}
 }while(next_permutation(a.begin(),a.end()));}for(auto&p:Y){for(int i=1;i<128;i++)o<<p.caps[i]<<(i==127?'\n':' ');}cerr<<"all raw maximal sources permitted for virtual vanisher: "<<nn<<" x "<<K<<" heavy raw "<<heavy<<" subcoset evaluations "<<scalar<<" exact prices\n";}

~~~~~~


<a id="item-d8438af2699d"></a>

### astra_max_plane/seven19_triple_loss_rankfiber.py

~~~~~~py
from seven19_triple_loss_lift import *
import ctypes,json,subprocess,os
def go(ty,dr,only=True):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];Z0=[];inte=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));inte.append(int(best[0]));zg=d@y-best[L].astype('int64').sum(axis=1);Z0.append(zg);Z.append(zg+best[0]-row[0])
 Z=np.array(Z);Z0=np.array(Z0);todo=np.flatnonzero(Z.max(axis=0)<=0);ids=np.where(np.any(Z0[:,todo]>0,axis=1))[0].tolist();print('unseparated',len(todo),'per-fiber prices',len(ids),flush=True)
 fn=dr/f'{ty}-fiber';fn.write_text(str(len(ids))+'\n'+'\n'.join(str(inte[i])+' '+' '.join(map(str,ys[i]))for i in ids)+'\n');subprocess.run([dr/'rankfiber',dr/f'{ty}.in',fn,fn.with_suffix('.max')],check=True);RR=np.loadtxt(fn.with_suffix('.max'),dtype=int).reshape(-1,127);X=np.broadcast_to(Z[:,:,None],(*Z.shape,127)).copy()
 for i,r in zip(ids,RR):X[i]=Z0[i,:,None]+inte[i]-r[None,:]
 Xmax=X.max(axis=0);print('per-fiber all',int(np.all(Xmax>0,axis=1).sum()),'remaining tmpl / parity',[(int(t),(np.where(Xmax[t]<=0)[0]+1).tolist())for t in range(180)if Xmax[t].min()<=0],flush=True)
 o=dr/f'{ty}-rankfiber-res.json';o.write_text(json.dumps(dict(ids=ids,m=RR.tolist(),inte=inte),separators=(',',':')))
 cert=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}_rank.json'
 if np.min(Xmax)<=0:return
 T=(X>0).reshape(len(ys),-1);left=np.ones(T.shape[1],dtype=bool);sel=[]
 while left.any():
  besti=int(np.argmax(T@left.astype(int)));assert np.any(T[besti]&left);sel.append(besti);left&=~T[besti]
 Y=ys[sel];cert.write_text(json.dumps([[[j,int(y[j])]for j in range(132)if y[j]]for y in Y],separators=(',',':')));print('final true fiber prices',len(sel),'minimal strict margin',int(X[sel].max(axis=0).min()),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-7a4069f51233"></a>

### astra_max_plane/seven19_triple_loss_rankhole.cpp

~~~~~~cpp
// For the *one* missing 4D row, allow every maximal ordinary noncut replacement, regardless of its 4D shadow. Delete all its diagonal points again. This orbit-dominating relaxation preserves all original hits of a vanisher. No multi-generation data required.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct Price{array<array<int,256>,16>s{};int off[2];int mx=-1,gamma=-1,of=0; vector<pair<int,int>> top;V a;int d=0,sig=0;B mask{};};
int trigger(V const&a,int d,int i,int j){int z=(a[i]+a[j]==0),u=(a[i]+a[j]==d);for(int v=0;v<8;v++)if(v!=i&&v!=j){z+=a[v]==0;u+=a[v]==d;}return z==5&&u==2;}
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),r(av[2]);ofstream o(av[3]);int n,nf,x,y,z,t,K;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto&v:F)f>>v.a>>v.b;r>>K;vector<Price>Y(K);B diag{};for(int m=0;m<128;m++)if(!((m^(m>>1))&21)){if(m<64)diag.a|=1ULL<<m;else diag.b|=1ULL<<(m-64);}
 B coset[128]{}; B gs[128]{}; for(int g=1;g<128;g++)for(int s=1;s<128;s++)if(!__builtin_parity(s&g)){if(s<64)coset[g].a|=1ULL<<s;else coset[g].b|=1ULL<<(s-64);if(g<64)gs[s].a|=1ULL<<g;else gs[s].b|=1ULL<<(g-64);}long long heavy=0,scalar=0; for(auto&p:Y){int w[132];r>>p.mx;for(int &v:w)r>>v;for(int s=1;s<128;s++)if(w[s-1])p.top.push_back({w[s-1],s});sort(p.top.rbegin(),p.top.rend());for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);p.s[i][m]=p.s[i][m&(m-1)]+(j?w[j-1]:0);}p.off[0]=w[130];p.off[1]=w[131];} long long nn=0;
 for(int j=0;j<n;j++){V a;int sig,d;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int m=1;m<128;m++){g[m]=g[m&(m-1)]+a[__builtin_ctz(m)];if(g[m]==d){if(m<64)b.a|=1ULL<<m;else b.b|=1ULL<<(m-64);}}
 bool good=true;for(auto q:F)if(!(q.a&b.a)&&!(q.b&b.b)){good=false;break;}if(!good)continue;nn++;B orig=b;b.a&=~diag.a;b.b&=~diag.b;uint8_t M[16];for(int i=0;i<8;i++){M[i]=(b.a>>(8*i))&255;M[8+i]=(b.b>>(8*i))&255;}int o0=trigger(a,d,x,y),o1=trigger(a,d,z,t); auto masked=[&](Price const&p,B h){int v=0;for(int i=0;i<8;i++)v+=p.s[i][(h.a>>(8*i))&255]+p.s[8+i][(h.b>>(8*i))&255];return v;};
 for(auto&p:Y){int sc=0;for(int i=0;i<16;i++)sc+=p.s[i][M[i]];
 if(sc+p.off[0]*o0+p.off[1]*o1<=p.mx)continue;
 auto setmax=[&](int v,int gamma,int off,B h){if(v>p.mx)p.mx=v,p.mask=h,p.a=a,p.d=d,p.sig=sig,p.gamma=gamma,p.of=off;};
 for(int h=0;h<2;h++)if(h?o1:o0){int u=h?z:x,v=h?t:y;int vmask=(1<<u)^(1<<v);if(vmask&128)vmask^=128;auto f=coset[vmask];if(!((orig.a&diag.a&f.a)||(orig.b&diag.b&f.b))){B hh={b.a&f.a,b.b&f.b};setmax(masked(p,hh)+p.off[h],vmask,1<<h,hh);}}
 if(sc<=p.mx)continue;heavy++;B eligible{~1ULL,~0ULL};for(auto [wt,s]:p.top){if(wt<=sc-p.mx-1)break;if((s<64?b.a>>s:b.b>>(s-64))&1){eligible.a&=gs[s].a;eligible.b&=gs[s].b;if(!(eligible.a|eligible.b))break;}}
 for(unsigned part=0;part<2;part++)for(U rem=part?eligible.b:eligible.a;rem;rem&=rem-1){int g=part*64+__builtin_ctzll(rem);auto f=coset[g];B h{b.a&f.a,b.b&f.b};scalar++;setmax(masked(p,h),g,0,h);}}
 }while(next_permutation(a.begin(),a.end()));}for(auto&p:Y){o<<p.mx<<' '<<p.sig<<' '<<p.d;for(auto v:p.a)o<<' '<<v;o<<' '<<p.mask.a<<' '<<p.mask.b<<' '<<p.gamma<<' '<<p.of<<'\n';}cerr<<"all raw maximal sources permitted for virtual vanisher: "<<nn<<" x "<<K<<" heavy raw "<<heavy<<" subcoset evaluations "<<scalar<<" exact prices\n";}

~~~~~~


<a id="item-e1626d457af2"></a>

### astra_max_plane/seven19_triple_loss_replay.cpp

~~~~~~cpp
// Cold integer verifier. Regenerates forbiddens directly from the 5-edge graph. Works in the 7 physical coordinates with the last bit zero. For an arbitrary vanisher use any noncut-normalized replacement and score it after erasing the 15 diagonal vertices. No optimizer, no saved maxima or direction masks.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <numeric>
using namespace std;using U=uint64_t;using V=array<int,8>;using E=array<int,2>;using B=array<U,2>;using W=array<int,132>;
void add(B&b,int s){b[s/64]|=U(1)<<(s%64);}bool touch(B a,B b){return (a[0]&b[0])||(a[1]&b[1]);}bool equal(int s,E e){return !((s>>e[0]^s>>e[1])&1);}
struct Price{int lut[16][256]{};W y;array<int,40>mx;int target;};
int val(Price const&w,B b){int k=0;for(int j=0;j<16;j++)k+=w.lut[j][(b[j>>3]>>(8*(j%8)))&255];return k;}
int main(int ac,char**av){assert(ac==5||ac==6);bool rank=ac==6;ifstream norms(av[1]),templates(av[2]),prices(av[3]);bool path=string(av[4])=="P";vector<E>G={{0,1},{2,3},{4,5},{0,2},{path?3:2,4}};set<B>F0; // rows of positive constraints
 for(int j=0;j<5;j++){E e=G[j];array<int,8>part{};int k=0;vector<int>rep;for(int u=0;u<8;u++)if(u!=e[0]&&u!=e[1])part[u]=k++,rep.push_back(u);part[e[0]]=part[e[1]]=6;rep.push_back(e[0]);bool fixed[7][7]{};for(int t=0;t<5;t++)if(t!=j){int a=part[G[t][0]],b=part[G[t][1]];assert(a!=b&&!fixed[a][b]);fixed[a][b]=fixed[b][a]=true;}
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){bool bad=fixed[a][b];for(int z=0;z<7;z++)bad=bad||(fixed[a][z]&&fixed[b][z]);if(!bad)continue;B h{};for(int s=1;s<128;s++)if(equal(s,e)&&equal(s,{rep[a],rep[b]}))add(h,s);F0.insert(h);}
  for(int t=0;t<j;t++){B h{};for(int s=1;s<128;s++)if(equal(s,e)&&equal(s,G[t]))add(h,s);F0.insert(h);}}
 vector<B>F(F0.begin(),F0.end());int expect=0;norms>>expect;assert(expect==1490);int nt;templates>>nt;assert(nt==180);vector<array<int,14>>T(nt);map<int,int>index;for(auto&r:T)for(auto &i:r){int v;templates>>v;if(!index.count(v)){int o=index.size();index[v]=o;}i=index[v];}
 const int keys=index.size(),hole=index.at(0);assert(keys<=40);int K;prices>>K;vector<Price>Q(K);W req{};for(int s=1;s<128;s++){req[s-1]=7;for(auto e:G)req[s-1]-=!equal(s,e);}for(int j=127;j<132;j++)req[j]=3;
 for(auto&w:Q){for(auto &u:w.y){prices>>u;assert(u>=0&&u<=4000000);}w.mx.fill(-1000000000);w.target=inner_product(w.y.begin(),w.y.end(),req.begin(),0);for(int j=0;j<16;j++)for(int m=1;m<256;m++){int s=8*j+__builtin_ctz(m);w.lut[j][m]=w.lut[j][m&(m-1)]+(s?w.y[s-1]:0);}}
 int cl[2][65536]{};for(auto const&[mask,id]:index){if(!mask)continue;bool edge=false;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int h=0;for(int s=1;s<16;s++)if(!equal(s,{i,j}))h|=1<<s;edge|=h==mask;}cl[edge][mask]=id+1;}
 int lift[16]{};B diagonal{};for(int s=1;s<16;s++){int y=0;for(int j=0;j<3;j++)if(s>>j&1)y|=3<<(2*j);if(s&8)y|=1<<6;lift[s]=y;add(diagonal,y);}
 long long oris=0,ad=0;int slots[4]{};for(int j=0;j<expect;j++){int d;V a;norms>>d;for(int&i:a)norms>>i;assert(is_sorted(a.begin(),a.end())&&accumulate(a.begin(),a.end(),0)==2*d);
 do {oris++;int g[128]{};B b{};for(int s=1;s<128;s++){g[s]=g[s&(s-1)]+a[__builtin_ctz(s)];if(g[s]==d)add(b,s);}bool ok=true;for(B h:F)if(!touch(b,h)){ok=false;break;}if(!ok)continue;ad++;int sb=0;for(int s=1;s<16;s++)if(g[lift[s]]==d)sb|=1<<s;
 int nf=0,tr[5]={};for(int t=0;t<5;t++){auto e=G[t];int c1=(a[e[0]]+a[e[1]]==d),cz=(a[e[0]]+a[e[1]]==0);for(int v=0;v<8;v++)if(v!=e[0]&&v!=e[1]){c1+=(a[v]==d);cz+=(a[v]==0);}tr[t]=cz==5&&c1==2;if(t<3)nf+=tr[t];}assert(nf<=1);int id=cl[nf][sb]-1;B hh{b[0]&~diagonal[0],b[1]&~diagonal[1]};
 for(auto&w:Q){int sf=tr[3]*w.y[130]+tr[4]*w.y[131];int ve=val(w,hh)+sf;if(!rank||(!sb&&!nf))w.mx[hole]=max(w.mx[hole],ve);if(id>=0){int a0=val(w,b)+sf+tr[0]*w.y[127]+tr[1]*w.y[128]+tr[2]*w.y[129];w.mx[id]=max(w.mx[id],a0);}}
 }while(next_permutation(a.begin(),a.end()));}
 for(auto&w:Q)for(int j=0;j<keys;j++)assert(w.mx[j]>=0);if(rank){ofstream f(av[5]);for(auto &w:Q){f<<w.mx[hole];for(auto &t:T){int h=w.target;for(int id:t)if(id!=hole)h-=w.mx[id];f<<' '<<h;}f<<'\n';}}int least=100000000;for(auto &t:T){int best=-1000000000;for(auto&w:Q){int rhs=w.target;for(int id:t)rhs-=w.mx[id];best=max(best,rhs);}least=min(least,best);}
 cout<<(rank?"first-stage full-rank projected roles and true maximal vanisher ":"joint full-rank projected rows plus arbitrary virtual vanisher ")<<(path?"P6":"Y221")<<" | normalized orientations "<<oris<<" | individually allowed "<<ad<<" | forbidden "<<F.size()<<" | templates "<<nt<<" | integer prices "<<K<<" | minimum strict margin "<<least<<"\n";cout.flush();assert(least>0);}

~~~~~~


<a id="item-98c5ae60f2f8"></a>

### astra_max_plane/seven19_triple_loss_replay.py

~~~~~~py
"""Cold replay: optionally pass already independently audited primitive Fourier-support tables; by default creates them from Cramer catalogue. No LP solver or saved orientation enumeration."""
import sys,json,subprocess,os
from pathlib import Path
import numpy as np
from seven19_triple_loss_lift import templates
from seven19_layers import signatures
P=Path(__file__).resolve().parent
def run(dr,kk,tab=None,spec=None):
 dr=Path(dr).resolve();dr.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(a):subprocess.run(list(map(str,a)),cwd=dr,check=True,env=env)
 if tab is None:
  from seven19_five_graph_replay import run as baseline
  baseline(dr,[]);tab=dr/'walsh-q';spec=dr/'p5spectra'
 T=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];lines=Path(spec).read_text().splitlines();assert len(lines)==6414;used=sorted({int(q.split(':')[0])for l in lines for q in l.split('|')[1].split()});H=signatures();a=sorted(r for i in used for r in H[T[i]]);assert len(a)==1490==len(set(a));fs=dr/'normal';fs.write_text(str(len(a))+'\n'+'\n'.join(' '.join(map(str,r))for r in a)+'\n')
 U=templates();ts=dr/'templates';ts.write_text(str(len(U))+'\n'+'\n'.join(' '.join(map(str,r))for r in U)+'\n');exe=dr/'fresh-replay';run(['c++','-O3','-std=c++17',P/'seven19_triple_loss_replay.cpp','-o',exe])
 for g in kk:
  js=P/f'certificate_examples/seven19_triple_loss_{g}.json';rank=P/f'certificate_examples/seven19_triple_loss_{g}_rank.json';rank6=P/f'certificate_examples/seven19_triple_loss_{g}_rank6.json';external=rank6.exists();use=(rank.exists()or external) and not js.exists();js=(rank6 if external else rank)if use else js;cert=json.loads(js.read_text());ys=[[0]*132 for s in cert]
  for y,s in zip(ys,cert):
   for i,z in s:assert y[i]==0 and z>0;y[i]=z
  pf=dr/f'prices-{g}';pf.write_text(str(len(ys))+'\n'+'\n'.join(' '.join(map(str,r))for r in ys)+'\n');cpp=[exe,fs,ts,pf,g]
  if not use:run(cpp);continue
  rhs=dr/f'{g}-targets';run(cpp+[rhs]);R=np.loadtxt(rhs,dtype=np.int64);assert R.shape==(len(ys),181)
  from seven19_triple_loss_input import run as geom
  gi=dr/f'{g}-geometry';geom(g,tab,spec,gi)
  rq=dr/f'{g}-rank-prices';rq.write_text(str(len(ys))+'\n'+'\n'.join(str(int(a))+' '+' '.join(map(str,y))for a,y in zip(R[:,0],ys))+'\n')
  rp=dr/'rankfibers';run(['c++','-O3','-std=c++17',P/'seven19_triple_loss_rankfiber.cpp','-o',rp]);out=dr/f'{g}-fibers';run([rp,gi,rq,out]);Z=np.loadtxt(out,dtype=np.int64);assert Z.shape==(len(ys),127) and np.all(Z>=R[:,0:1])
  if external:
   from seven19_triple_loss_singletonfiber import build,scan
   hh,bb,gg=build();S=np.array([np.minimum(Z[j,63],scan(hh,bb,gg,np.array(y,dtype=np.int64),int(R[j,0])))for j,y in enumerate(ys)]);Z=np.c_[Z[:,:63],Z[:,64:],S]
  margin=(R[:,1:,None]-Z[:,None,:]).max(axis=0);assert np.all(margin>0);print('PASS 180 full-rank templates ×127 possible vanisher rank fibers, exact integer role max / incidence and two different cost charts, minimum strict margin',int(margin.min()),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],*sys.argv[3:])

~~~~~~


<a id="item-9b7898c8f972"></a>

### astra_max_plane/seven19_triple_loss_singletonfiber.py

~~~~~~py
"""When the primitive deficient normal has gamma=64, every hit lies in x6=0 (the reference label is 7). This fiber is an actual 6-cube: full-rank six-dimensional traces must really avoid the 3D matching diagonal; a deficient one also lies in a second nonzero F2 character zero-fiber. No offmatching cut can be triggered in this singleton case."""
from seven19_triple_loss_lift import *
import json,ctypes
def build():
 P=Path(__file__).resolve().parent;pts=np.array([(s>>np.arange(6))&1 for s in range(64)],dtype=np.int16);O=[]
 for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines():
  d,_,*a=map(int,l.split());aa=np.array(sorted(set(itertools.permutations(a))),dtype=np.int16)[:,:6];m=np.packbits((aa@pts.T)==d,axis=1,bitorder='little').copy().view('<u8').ravel();O.append(m)
 h=np.unique(np.concatenate(O));assert len(h)==223559
 b=np.uint64(sum(1<<s for s in range(1,64)if ((s^(s>>1))&21)==0));G=np.array([sum(1<<s for s in range(64)if not (s&q).bit_count()%2)for q in range(1,64)],dtype=np.uint64);return h,b,G
def scan(h,b,G,y,native):
 wt=np.r_[0,y[:63]];s0=np.arange(256,dtype=np.uint16);s=np.zeros((8,256),dtype='i')
 for i in range(8):
  for j in range(8):s[i]+=wt[8*i+j]*((s0>>j)&1)
 def lam(v):
  m=v.copy().view('u1').reshape(-1,8);return sum(s[i,m[:,i]]for i in range(8))
 m=np.maximum(native,lam(h[(h&b)==0]).max());Z=h[(h&b)!=0]&~b;v=lam(Z);Z=Z[v>m]
 B=np.full(63,m,dtype=int)
 for j,g in enumerate(G):
  if len(Z):B[j]=max(B[j],lam(Z&g).max())
 return B
def run(ty,dr):
 dr=Path(dr);R=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));bst=np.empty(65536,dtype='i');ix=bst.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];p=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');q=json.loads((dr/f'{ty}-rankfiber-res.json').read_text());ids=q['ids'];a=build();h,b,g=a;print('native sixcube',len(h),'full rows avoid diagonal',np.count_nonzero((h&b)==0),flush=True);f=np.array(q['m']);basis=[];q0=[];new=[];Zb=[]
 e=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype='i');d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in e),[3]*5]
 for j,y in enumerate(ys):
  K.price(p(R),len(R),p(y),p(bst),p(ix));n0=int(bst[0]);target=d@y-bst[L].astype('int64').sum(axis=1)+n0;b0=Q['m'][j][0];caps=f[ids.index(j)]if j in ids else np.full(127,b0)
  rb=min(b0,caps[63]);q2=np.minimum(rb,scan(h,b,g,y,n0));q0.append(n0);basis.append(target);Zb.append(np.r_[caps[:63],caps[64:],q2]);new.append(q2.tolist())
 Z=np.array(basis)[:,:,None]-np.array(Zb)[:,None,:];print('six-slice native final',int((Z.max(axis=0).min(axis=1)>0).sum()),'exceptions',[(int(i),(np.where(v<=0)[0]+1).tolist())for i,v in enumerate(Z.max(axis=0))if min(v)<=0],flush=True)
 if Z.max(axis=0).min()<=0:return
 B=(Z>0).reshape(len(ys),-1);unknown=np.ones(B.shape[1],dtype=bool);sel=[]
 while unknown.any():
  j=int(np.argmax(B@unknown.astype(int)));assert (B[j]&unknown).any();sel.append(j);unknown&=~B[j]
 pth=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}_rank6.json';pth.write_text(json.dumps([[[i,int(ys[j,i])]for i in np.flatnonzero(ys[j]).tolist()]for j in sel],separators=(',',':')));print('good',len(sel),'margin',int(Z[sel].max(axis=0).min()),flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-fcb0024a6b6a"></a>

### astra_max_plane/seven19_triple_loss_strict.py

~~~~~~py
from seven19_triple_loss_lift import *
import ctypes,json,subprocess,os
def go(ty,dr):
 dr=Path(dr);Q=np.array(templates());M=atlas(dr/f'{ty}.bin');K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 Y=[np.array(json.load(open(s)),dtype='i')for s in sorted((dr/f'{ty}.priced').glob('*.json'))];assert Y
 F0=(dr/f'{ty}-y');F0.write_text(str(len(Y))+'\n'+'\n'.join(' '.join(str(i)for i in w)for w in Y)+'\n');subprocess.run([dr/'anyhole',dr/f'{ty}.in',F0,F0.with_suffix('.max')],check=True)
 native=[];whole=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,l in zip(Y,F0.with_suffix('.max').read_text().splitlines()):
  K.price(P(M),len(M),P(y),P(best),P(ix));assert np.all(best[Q]>=0);native.append(d@y-best[Q].astype('int64').sum(axis=1));z=int(l.split()[0]);assert z>=best[0];best[0]=z;whole.append(d@y-best[Q].astype('int64').sum(axis=1))
 for name,Z in [('normalized',native),('all actual',whole)]:
  m=np.max(Z,axis=0);print(ty,name,'prices',len(Y),'certified',int((m>0).sum()),'minimum margin',m.min(),'open',np.where(m<=0)[0].tolist(),flush=True)
 return whole
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-f33b4553a778"></a>

### astra_max_plane/seven19_triple_loss_types.py

~~~~~~py
"""All labelled target spectra when a perfect matching and an additional sheet die. Any one of 6414 Walsh spectra that fails this four-bin transport is excluded in the extra-death case for ALL five-cut seven-dimensional graphs with three disjoint true cuts. Loose: each row may realize each projected role without regard to other rows. Exact 4D type follows the separate all-real 180-system classification."""
from pathlib import Path
from itertools import combinations
from functools import cache
from collections import Counter
import numpy as np,sys
from seven19_layers import signatures

def check(tab,spec,marked=True):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];lines=Path(spec).read_text().splitlines();h=[tuple(tuple(map(int,z.split(':')))for z in s.split('|')[1].split())for s in lines];seen={j for f in h for j,n in f};sides=np.array([[int(i in v)for i in range(5)]for k in(1,2)for v in combinations(range(5),k)],dtype=np.int16);PS=[];P2=[]
 for ed in combinations(combinations(range(8),2),3):
  used=set(x for e in ed for x in e)
  if len(used)<6:continue
  part=[*ed,*[(i,)for i in range(8)if i not in used]];PS.append([[j in ss for j in range(8)]for ss in part]);P2.append(ed)
 M=np.array(PS,dtype=np.int16);P2=np.array(P2);assert len(M)==420;masks={}
 for idx in seen:
  m=0
  for d,*v in H[I[idx]]:
   a=np.array(v,dtype=np.int16);q=M@a;ss=np.sort(q,axis=1);vct=(a>0).sum();empt=~np.any(q@sides.T==d,axis=1);true=np.all(ss==[0,0,0,d,d],axis=1);f=(a[P2[:,:,0]]+a[P2[:,:,1]]);null=(a==0).sum()-(a[P2[:,:,0]]==0)-(a[P2[:,:,1]]==0)+(f==0);num=(a==d).sum()-(a[P2[:,:,0]]==d)-(a[P2[:,:,1]]==d)+(f==d);pay=np.any((null==5)&(num==2),axis=1);A0=np.all(ss==[-d,0,d,d,d],axis=1)&~pay;P0=np.all(ss==[-2*d,d,d,d,d],axis=1)&~pay
   for z in range(3):m|=(1<<z) if np.any(true&pay&((q[:,:3]==d).sum(axis=1)==z))else 0
   for z in range(4):m|=(1<<(3+z))if np.any(A0&(((q[:,:3]==0).any(axis=1).astype(int)+2*(q[:,:3]==-d).any(axis=1).astype(int))==z))else 0
   for z in range(2):m|=(1<<(7+z))if np.any(P0&((q[:,:3]==-2*d).any(axis=1)==z))else 0
   m|=(1<<9)if np.any(empt&~pay)else 0
  masks[idx]=m
 from four15_real_templates import run,E as E4,C as C4
 U=run();S=[1,2,4,8,15];templates=set()
 for perm in __import__('itertools').permutations(range(5)):
  Mset={v for v in range(5)if perm[v]<3};
  for row in U:
   t=[9];L=[sum(v in Mset for v in x)for x in E4]+[sum(v in Mset for v in E4[0])];L.remove(2);L.remove(2);t+=L
   for h0 in row:
    non=[i for i,x in enumerate(S)if not(h0>>x&1)]
    if len(non)==1:t.append(7+(non[0]in Mset))
    else:
     zz=next(i for i in non if sum(h0>>(S[i]^S[j])&1 for j in range(5)if j!=i)==3);nn=next(i for i in non if i!=zz);t.append(3+(zz in Mset)+2*(nn in Mset))
   templates.add(tuple(t.count(i)for i in range(10)))
 subsets=np.arange(1,1024,dtype=np.int32);ex=np.stack([(subsets>>k)&1 for k in range(10)],axis=0);dem=np.array(sorted(templates),dtype=np.int16)@ex;surv=[]
 for i,f in enumerate(h):
  ct=sum(n*((masks[j]&subsets)!=0).astype(np.int16)for j,n in f)
  if np.any(np.all(ct>=dem,axis=1)):surv.append(i)
 print('extra-death all-labelled template roles',len(seen),'normals',sum(len(H[I[j]])for j in seen),'template histogram types',len(templates),'retain',len(surv),'of',len(h),flush=True);return surv
if __name__=='__main__':
 import json
 s=check(sys.argv[1],sys.argv[2]);
 if len(sys.argv)>3:Path(sys.argv[3]).write_text(json.dumps(s))

~~~~~~


<a id="item-6e290a6e68e2"></a>

### astra_max_plane/seven19_triple_loss_virtual.py

~~~~~~py
"""Batched separation for arbitrary (not necessarily normalized) original vanisher: the 13 other slots preserve their full-rank 4D traces on maximal extension; the unstructured vanisher is dominated by any noncut-normalized source with its 15 four-base points erased, including sources with nonempty original shadow."""
from seven19_triple_loss_lift import *
import ctypes,json,subprocess,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def work(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates(),dtype=int);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 def oracle(y):
  assert y.dtype==np.int32 and y.shape==(132,) and min(y)>=0 and max(y)*132<1.5e9;K.price(P(M),len(M),P(y),P(best),P(ix))
 C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 def vectors(R):return np.c_[np.unpackbits(R['mask'].copy().view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int8),*[(R['trig']==j)for j in range(3)],R['off']&1,(R['off']>>1)&1]
 def vh(v):
  _,sig,den,*tail=v;a=tail[:8];b1,b2=tail[8:];of=0
  for k,(i,j) in enumerate(C0[3:]):
   aa=[a[i]+a[j]]+[a[z] for z in range(8)if z not in(i,j)]
   if sorted(aa)==[0]*5+[den]*2:of|=1<<k
  return np.array([((b1,b2),sig,0,-1,of,(den,*a),(0,0,0))],dtype=dt)
 dd=dr/f'{ty}-virtual';dd.mkdir(exist_ok=True);old=dr/f'{ty}-y';ys=[list(map(int,l.split()))for l in old.read_text().splitlines()[1:]];mx=[list(map(int,l.split()))for l in old.with_suffix('.max').read_text().splitlines()];assert len(ys)==len(mx);Q0=dd/'all.json';
 if Q0.exists():D=json.loads(Q0.read_text());ys,mx=D['y'],D['m']
 US={};done=set();pool=set(json.loads((dr/f'{ty}.cache').read_text()));pool.update(map(int,np.where(M['trig']>=0)[0]))
 def ingest(yp,row):
  y=np.array(yp,dtype='i');oracle(y);r=vh(row);assert int((vectors(r)[0]*y).sum())==row[0];US[tuple(row[1:])]=r;assert row[0]>=best[0];best[0]=row[0];gap=d@y-best[L].astype('int64').sum(axis=1);done.update(map(int,np.where(gap>0)[0]))
 for w,v in zip(ys,mx):ingest(w,v)
 for wave in range(15):
  if len(done)==180:break
  print('wave',wave,'certified true',len(done),'supplement vanisher pool',len(US),flush=True);subset=set(done);waves=[];S=np.concatenate(list(US.values()));SX=vectors(S);feas=[]
  for t in range(180):
   if t in subset:continue
   F,count=np.unique(L[t],return_counts=True);look={s:j for j,s in enumerate(F)}
   for it in range(30):
    ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(M['base'][ids],F)];X=np.r_[vectors(M[ids]),SX];G=np.array([look[s]for s in M['base'][ids]]+[look[0]]*len(S));n=len(G);Q=G[:,None]==np.arange(len(F));aa=np.c_[-X.T,-np.ones(132)];qe=np.c_[Q.T,np.zeros(len(F))];s=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-d,A_eq=csc_matrix(qe),b_eq=count,bounds=(0,None),method='highs',options={'presolve':True});assert s.success
    if s.fun<1.e-7:feas.append(t);break
    y=np.maximum(0,np.rint(-s.ineqlin.marginals*2e6)).astype('i');oracle(y);pool.update(map(int,ix[best>=0]));best[0]=max(best[0],(SX@y).max());gap=d@y-best[L].astype('int64').sum(axis=1);lk=set(map(int,np.where(gap>0)[0]))-subset
    if lk:waves.append(y.tolist());subset|=lk
    if t in subset:break
  if not waves:print('no new candidate; relaxed feasible',feas,flush=True);break
  fn=dd/'jobs';fn.write_text(str(len(waves))+'\n'+'\n'.join(' '.join(map(str,y))for y in waves)+'\n');subprocess.run([dr/'anyhole',dr/f'{ty}.in',fn,dd/'results'],check=True);RR=[list(map(int,s.split()))for s in(dd/'results').read_text().splitlines()];before=len(done)
  for w,v in zip(waves,RR):ingest(w,v)
  ys+=waves;mx+=RR;Q0.write_text(json.dumps(dict(y=ys,m=mx),separators=(',',':')));print('post native complete',ty,len(done),'new',len(done)-before,'total prices',len(ys),'sample feasible',len(feas),flush=True)
 print('all certified',ty,len(done),'of 180',sorted(set(range(180))-done),flush=True)
if __name__=='__main__':work(*sys.argv[1:])

~~~~~~


<a id="item-65abf4a25191"></a>

### astra_max_plane/seven19_triple_postfilter.py

~~~~~~py
"""Every normalized 7D system on either certified five-cut tree must hit its sole triple-matching diagonal in every noncut. Remove failing labelled choices before the rich-coordinate integer propagation, never use a time-out as NO."""
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
from itertools import combinations
import numpy as np,json,sys,os,time
def diagonal(g):
 assert g in (184844288,218693632);allE=list(combinations(range(8),2));edges=[e for j,e in enumerate(allE)if g>>j&1];mm=[M for M in combinations(edges,3)if len(set(sum(M,())))==6];assert len(mm)==1;return np.array([s-1 for s in range(1,128)if all(((s>>i^s>>j)&1)==0 for i,j in mm[0])])
def cut(J):
 assert J['layers']==[min(i.bit_count(),8-i.bit_count())-1 for i in range(1,128)];side=diagonal(J['graph']);assert len(side)==15;op={};orig=leg=0
 for k,W in J['options'].items():orig+=len(W);op[k]=W[np.any(W[:,side],axis=1)];leg+=len(op[k])
 print('diagonal postfilter',orig,'native choices to',leg,flush=True);return{**J,'options':op}
if __name__=='__main__':
 ds=Path(sys.argv[1]);dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);J=cut(get(ds/'deep.json'));ids=json.loads((ds/'ids').read_text());sec=float(sys.argv[3])if len(sys.argv)>3 else 0
 for k,i in enumerate(ids):
  if any((z:=p/f'{i}.json').exists()and json.loads(z.read_text())['st']=='NO'for p in (ds/'multi',ds/'multi4')):continue
  fd=dr/f'{i}.json'
  if fd.exists():continue
  z=solve(J,k,time.monotonic()+sec)
  if z['st']=='NO':n=test(J,k,z['tree']);fd.write_text(json.dumps(z,separators=(',',':')));print('true new normalized diagonal qualification',i,n,flush=True)

~~~~~~


<a id="item-f27b03f43fc3"></a>

### astra_max_plane/seven19_true_primal_seed.cpp

~~~~~~cpp
// EXPERIMENTAL CONSTRUCTIVE only. Search for an original feasible completion among a supplied real physical catalogue. Failure is never an impossibility certificate. Save best fully checkable bitmask selection and true point heights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>
using namespace std;using U=uint64_t;struct B{U x,y;};int main(int ac,char**av){assert(ac>=4);ifstream f(av[1]);mt19937_64 rng(ac>4?strtoull(av[4],0,10):8181);int L,N;f>>L>>N;array<int,128>d{},cov{};for(int s=1;s<128;s++)f>>d[s];vector<B>X(N);vector<vector<int>>pts(N);for(int i=0;i<N;i++){f>>X[i].x>>X[i].y;for(int s=1;s<128;s++)if((s<64?X[i].x:X[i].y)>>(s%64)&1)pts[i].push_back(s);}assert(f);vector<int>sel(L),opt(L);vector<int>freq(N);int best=19999,D=0;auto start=chrono::steady_clock::now();auto add=[&](int j,int delta){for(int s:pts[j])cov[s]+=delta;};long long it=0;int prev=0,age=0;double secs=atof(av[3]);array<int,128>w{};for(int j=0;j<L;j++)sel[j]=rng()%N,add(sel[j],1),freq[sel[j]]++;auto rank=[&](int j,B const&s){return __builtin_popcountll(X[j].x&s.x)+__builtin_popcountll(X[j].y&s.y);};for(;;){if((it&255)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>secs)break;++it;int z=0,c2=0;for(int s=1;s<128;s++)if(cov[s]<d[s])z+=d[s]-cov[s],c2+=(d[s]-cov[s])*(d[s]-cov[s]);if(z<best){best=z;opt=sel;age=0;ofstream o(av[2]);o<<best<<"\n";for(int j:sel)o<<j<<" ";o<<"\n";for(int s=1;s<128;s++)o<<cov[s]<<" ";o<<"\n";if(!best)break;}if(z<prev)age=0;else age++;prev=z;if((it%900)==0||(age>55&&(rng()%41)==0)){for(int j:sel)add(j,-1),freq[j]--;int shake=(it%900)==0?L:2+rng()%max(1,L-1);for(int j=0;j<L;j++){sel[j]=(j<shake)?rng()%N:opt[j];add(sel[j],1);freq[sel[j]]++;}age=0;for(int s=1;s<128;s++)w[s]=w[s]*2/3;continue;}
 if((it&7)==0){int idx=0;for(int s=1;s<128;s++)if(cov[s]<d[s]&&int(rng()%++idx)==0)w[s]=min(31,w[s]+1);}
 int j=rng()%L;int old=sel[j];add(old,-1);freq[old]--;B S[7]{};int th=1+rng()%4;for(int s=1;s<128;s++){int miss=d[s]-cov[s];if(miss<=0)continue;auto place=[&](int k){if(s<64)S[k].x|=U(1)<<s;else S[k].y|=U(1)<<(s-64);};place(0);if(miss>=2)place(1);if(miss>=3)place(2);if(w[s]>=th)place(3);if(w[s]>=th+3)place(4);if(w[s]>=th+8)place(5);if((rng()&3)==0)place(6);}
 int cand=-1,mx=-10000,tie=0;const int q4=(it&63)<50?3:7,T=age>14&&((rng()&3)==0)?1:0;for(int h=0;h<N;h++){if(T&&h==old)continue;int t=19*rank(h,S[0])+8*rank(h,S[1])+7*rank(h,S[2])+q4*rank(h,S[3])+q4*rank(h,S[4])+q4*rank(h,S[5])+3*rank(h,S[6])-2*freq[h];if(t>mx){mx=t;cand=h;tie=1;}else if(t==mx&&rng()%++tie==0)cand=h;}assert(cand>=0);sel[j]=cand;add(cand,1);freq[cand]++;}
 cout<<"finite-primal slots "<<L<<" physical pool "<<N<<" swaps "<<it<<" best original deficit "<<best<<"\n";}

~~~~~~


<a id="item-3a4a28dfdfd0"></a>

### astra_max_plane/seven19_true_primal_seed.py

~~~~~~py
"""Constructive search only; no negative search result used as proof. Fixed responders and all proposed extra rows are genuine 127-point real hyperplanes. Sources include two-fold arrangement rows plus all >=30-vertex maximal rows and all unit-weight columns. Original multiplicities are checked whenever a candidate is saved."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import sys,subprocess,os,random,json
import numpy as np
from seven19_joint_twofold_original import physical
from seven19_twofold_sources import CUT,cut,E
P=Path(__file__).resolve().parent
@lru_cache(None)
def dense():
 ans={}
 for ln in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,*aa=map(int,ln.split());a=aa[:-2];v=[0]
  for x in a[:7]:v +=[u+x for u in v]
  if v.count(d)<30 and not(d==1 and max(a)<=1):continue
  for b in set(permutations(a)):
   v=[0]
   for x in b[:7]:v +=[u+x for u in v]
   h=sum(1<<i for i,w in enumerate(v)if w==d)
   if h not in CUT:ans[h]=(d,b)
 return ans
def recover(h):
 if h in dense():return [dense()[h][0]]+list(dense()[h][1])
 import sympy as sp
 X=sp.Matrix([[s>>i&1 for i in range(7)]for s in range(1,128)if h>>s&1]);pt,par=X.gauss_jordan_solve(sp.ones(X.rows,1))
 for t in range(2,1000):
  z=pt.subs({p:t**(j+1)for j,p in enumerate(par)});d=sp.ilcm(1,*[sp.denom(v)for v in z]);a=[int(v*d)for v in z];a+=[int(2*d-sum(a))];r=sum(1<<s for s in range(1,128)if sum(x for i,x in enumerate(a)if s>>i&1)==d)
  if r==h:return [int(d)]+a
 raise AssertionError
def go(root,k,out,secs,threshold):
 r=Path(root);z=Path(out);z.mkdir(parents=True,exist_ok=True);K=int(k);SEC=float(secs);TH=int(threshold);exe=z/'hunt';subprocess.run(['c++','-O3','-march=native','-std=c++17',P/'seven19_true_primal_seed.cpp','-o',exe],check=True)
 def inp(f,g,base,H,d,L):
  with f.open('w')as u:print(L,len(H),file=u);print(*d[:127],file=u);[print(h%(1<<64),h>>64,file=u)for h in H]
 cases=[]
 if not K:cases=[(int(q.split()[0]),-1,[])for q in(r/'atlas83.tsv').read_text().splitlines()if int(q.split()[1]) in(6,7,8)]
 else:
  for d in sorted(r.glob(f'*-{K}')):
   if not(d/'x.keep').exists():continue
   lines=(d/'input').read_text().splitlines();g=int(d.name.split('-')[0]);n=int(lines[0].split()[2]);rows=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+n]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');ky=np.fromfile(d/'x.key','<i4').reshape(-1,K)
   for i in ids:cases.append((g,int(i),[rows[k]for k in ky[i]]))
 random.Random(7192).shuffle(cases);Dd=dense()
 for g,i,extra in cases:
  f=z/'current';b=z/'best';cc,fb,D,L=physical(g,extra,True);H=sorted(({h for h in Dd if all(h&v for v in fb)}|set(cc)));inp(f,g,extra,H,D,L)
  rs=subprocess.run([exe,f,b,str(SEC),str(g+i+71323)],capture_output=True,text=True,check=True);ls=b.read_text().splitlines();v=int(ls[0]);ans=list(map(int,ls[1].split()));cs=[cut(*e)for j,e in enumerate(E)if g>>j&1];sheets=cs+extra+[H[j]for j in ans];cov=[sum(q>>j&1 for q in sheets)for j in range(1,128)];gap=sum(max(0,7-x)for x in cov);assert gap==v and len(sheets)==19
  print(g,i,len(H),v,flush=True)
  if v<=TH:
   rec=dict(g=g,base=i,sum_deficit=v,hit_histogram={a:cov.count(a)for a in set(cov)},planes=[recover(h) if h not in CUT else [1]+[int(j in next(e for e in E if cut(*e)==h))for j in range(8)]for h in sheets]);(z/f'near-{g}-{i}-{v}.json').write_text(json.dumps(rec))
  if not v:return
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-319e8c3cd4f5"></a>

### astra_max_plane/seven19_twin_chain.py

~~~~~~py
"""Use coordinate twin classes of given simple graph as a stabilizer flag. No symmetry imposed on any completion; the mark order is a mere indexing choice."""
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text();s=s.replace('int pkey(int i,int fm)',r'''vector<vector<int>>tw;vector<int>marks;int lastL;
int pointkey(int i,int l){int a=i+1;auto ch=[&](int u){int fm=0,k=0;for(int j=0;j<l;j++){fm|=1<<marks[j];k=2*k+((u>>marks[j])&1);}for(auto&t:tw){int s=0,free=0;for(int h:t)if(!(fm>>h&1)){s+=(u>>h)&1;free++;}k=(1+free)*k+s;}return k;};return min(ch(a),ch(255^a));}
int ignorekey(int i,int fm)''')
s=s.replace('for(int l=0;l<8;l++){auto&o=L[l]','for(int l=0;l<=lastL;l++){auto&o=L[l]').replace('int k=pkey(i,fm);','int k=pointkey(i,l);')
a='map<array<int,9>,int>mp;for(int i=0;i<A.size();i++){auto k=A[i].a;for(int j=0;j<8;j++)k[1+j]=A[i].a[1+ord[j]];sort(k.begin()+1+l,k.end());'
b='map<pair<array<int,9>,int>,int>mp;for(int i=0;i<A.size();i++){int fm=0;auto c=A[i].a;for(int j=0;j<l;j++)fm|=1<<marks[j];int pos=1;for(int j=0;j<l;j++)c[pos++]=A[i].a[1+marks[j]];for(auto&t:tw){int st=pos;for(int h:t)if(!(fm>>h&1))c[pos++]=A[i].a[1+h];sort(c.begin()+st,c.begin()+pos);}assert(pos==9);auto k=make_pair(c,A[i].type);'
assert a in s;s=s.replace(a,b).replace('if(l==7){win=true;','if(l==lastL){win=true;')
s=s.replace('for(int&i:ord)f>>i;for(int&i:D)', '''for(int&i:ord)f>>i;int adj[8]={},bit=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,bit++)if(g>>bit&1){adj[i]|=1<<j;adj[j]|=1<<i;}for(int j:ord){bool ok=false;for(auto&t:tw){int i=t[0];if(((adj[i]^adj[j])&~((1<<i)|(1<<j)))==0){t.push_back(j);ok=true;break;}}if(!ok)tw.push_back({j});}for(int i:ord)for(auto&t:tw)if(find(t.begin(),t.end()-1,i)!=t.end()-1)marks.push_back(i);lastL=marks.size();for(int&i:D)''')
s=s.replace('int m=o.b.size(),nc=K+o.P.size();','int m=o.b.size(),nc=K+o.P.size();vector<int>nper(quota.size());for(auto&b:o.b)nper[b.ty]++;')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);','int mi=nper[b.ty]==1?max(0,quota[b.ty]):0,mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);')
s=s.replace('Sel s;vector<int>y(nc);auto root=', 'Sel s;vector<int>y(nc),left=quota;vector<int>last(quota.size(),-1);for(int i=0;i<m;i++)last[o.b[ids[i]].ty]=i;auto root=')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min({rem,b.cap,quota[b.ty]>=0?quota[b.ty]:h});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);','int mi=last[b.ty]==i?max(0,left[b.ty]):0,mx=min({rem,b.cap,quota[b.ty]>=0?left[b.ty]:h});for(int z=mi;z<=mx;z++){if(quota[b.ty]>=0)left[b.ty]-=z;if(z)s.emplace_back(j,z);')
s=s.replace('r(r,i+1,rem-z);for(int k=0;k<nc;k++)','r(r,i+1,rem-z);if(quota[b.ty]>=0)left[b.ty]+=z;for(int k=0;k<nc;k++)')
# Always expose general-cap parent composition branches with exact available residuals.
Path(sys.argv[2]).write_text(s)

~~~~~~


<a id="item-4928e3fd398c"></a>

### astra_max_plane/seven19_two_colour_sat.py

~~~~~~py
"""Independent finite SAT cross-check for a fixed 12-responder minimum (five-cut case). Remaining two anonymous real original hyperplanes get GLOBAL membership variables. For each colour forbid the actual minimal nonflat triples and quadruples induced on every 3D Boolean section. A real cover yields a satisfying assignment; UNSAT excludes the branch, UNKNOWN never does. Primary publication proof does not trust a black-box status."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys,os
from seven19_z3_native_probe import SMT
from seven19_backbone_local import parts,faces
from seven19_trigger_sources import E7
@lru_cache(None)
def circuits():
 F=faces();bad={m for m in range(128)if not any((m&q)==m for q in F)};sm=[m for m in bad if all((m^(1<<j))not in bad for j in range(7)if m>>j&1)];U=set()
 for B in parts(4):
  idx=[min((t:=sum(B[j]for j in range(3)if s>>j&1)),255^t)for s in range(1,8)]
  for m in sm:U.add(tuple(sorted(idx[j]for j in range(7)if m>>j&1)))
 return sorted(U,key=lambda x:(len(x),x))
def parse(inp):
 l=Path(inp).read_text().splitlines();g,L,N,nA,*old=map(int,l[0].split());assert L==2;D=list(map(int,l[1].split()));X=[];V=[]
 for z in l[2:2+N]:
  a,b,*v=map(int,z.split());X.append(a+(b<<64));V.append(v)
 return g,old,D,X,V
def sc(x,y):return 'false'if x else 'true'
def card(q,k,op):
 if op=='at-least':
  if k<=0:return 'true'
  if k>len(q):return 'false'
 else:
  if k<0:return 'false'
  if k>=len(q):return 'true'
 return '((_ '+op+' '+str(k)+') '+' '.join(q)+')'
def make(inp,m,both=True):
 g,old,D,H,V=parse(inp);du=[j for j,v in enumerate(V)if sum(t>=0 for t in v)==2];sel=[du[j]for j in range(len(du))if m>>j&1];sg=[f'x{i}'for i in range(len(H))];cls=[old[e]|sum(1<<V[j][e]for j in sel if V[j][e]>=0)for e in range(5)];tri=[sum(1<<E7.index(pair)for pair in combinations(t,2))for t in combinations(range(7),3)]; asserts=[];inds=[]
 for e in range(5):
  single=[j for j,v in enumerate(V)if v[e]>=0 and sum(a>=0 for a in v)==1 and not(cls[e]>>v[e]&1) and not any((t&(cls[e]|1<<v[e]))==t for t in tri)];r=max(0,7-cls[e].bit_count())
  if not r:continue
  inds+=single;X=[sg[j]for j in single];asserts+=[card(X,r,'at-least'),card(X,r,'at-most')]
  for b in range(21):asserts+=[card([sg[j]for j in single if V[j][e]==b],1,'at-most')]
  for t in tri:asserts+=[card([sg[j]for j in single if t>>V[j][e]&1],2-(t&cls[e]).bit_count(),'at-most')]
 free=lambda c,s:f'y{c}_{s}';Z=circuits()if both else[c for c in circuits()if len(c)==3]
 for c in (0,1):
  for Q in Z:asserts.append('(not (and '+' '.join(free(c,s)for s in Q)+'))')
 for s in range(1,128):
  req=D[s-1]-sum(H[j]>>s&1 for j in sel);a=[sg[j]for j in inds if H[j]>>s&1]+[free(c,s)for c in(0,1)];asserts.append(card(a,req,'at-least'))
 dec=[sg[j]for j in inds]+[free(c,s)for c in(0,1)for s in range(1,128)]
 return '\n'.join([f'(declare-const {v} Bool)'for v in dec]+['(assert '+v+')'for v in asserts if v!='true'])
def go(d,mm,out,ms):
 d=Path(d);out=Path(out);out.mkdir(parents=True,exist_ok=True);ms=int(ms)
 masks=list(map(int,Path(mm).read_text().split()));import random;random.Random(127831).shuffle(masks)
 for m in masks:
  f=out/str(m)
  if f.exists():continue
  r=SMT();txt=make(d/'input',m);v=r.call(f'(set-option :timeout {ms})\n(set-logic QF_FD)\n'+txt+'\n(check-sat)');f.write_text(v);print(m,v.strip(),flush=True);import ctypes as cc;r.lib.Z3_del_context.argtypes=[cc.c_void_p];r.lib.Z3_del_context(r.ctx)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-98f9e4e8e14c"></a>

### astra_max_plane/seven19_two_planes.hpp

~~~~~~hpp
// Exact real two-hyperplane multicover oracle on seven Boolean coordinates. A set S lies on a nonorigin hyperplane iff [A|1] and A have equal rank. Since every <=8 order minor of our 0/1 augmented rows has abs <=8^4=4096, reduction modulo 8191 preserves all relevant ranks. We may assign each one-needed point to either color, while all two-needed points are assigned jointly to both.
#pragma once
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
namespace Native2{
using T=uint64_t;using B=std::array<T,2>;static constexpr int p=8191;static int inv[p];
struct Sys{std::array<std::array<int16_t,8>,7> a{};int rank=0;};
inline int ad(Sys const&s,int pt,Sys*out=nullptr){
 std::array<int,8>v{};for(int i=0;i<7;i++)v[i]=(pt>>i)&1;v[7]=1;
 for(int i=0;i<7;i++)if(v[i]){
  if(!s.a[i][i]){
   if(out){*out=s;out->rank++;int k=inv[v[i]];for(int j=i;j<8;j++)out->a[i][j]=(v[j]*k)%p;}return 1;
  }
  int k=v[i];for(int j=i+1;j<8;j++){int z=(v[j]-k*s.a[i][j])%p;v[j]=z<0?z+p:z;}
 }
 return v[7]?-1:0;
}
inline bool ge(B x,B y){return !(x[0]&~y[0])&&!(x[1]&~y[1]);}inline void set(B&s,int j){s[j>>6]|=T(1)<<(j&63);} inline void del(B&s,int j){s[j>>6]&=~(T(1)<<(j&63));}
struct Exp{Sys q;B hit{},bad{};};inline Exp full(Sys const&q){Exp a;a.q=q;for(int s=1;s<128;s++){int v=ad(q,s);if(!v)set(a.hit,s);if(v<0)set(a.bad,s);}return a;}
inline bool branch(Exp const&A,Exp const&C,B q,bool eq=false){
 for(int i=0;i<2;i++){q[i]&=~(A.hit[i]|C.hit[i]);if(q[i]&A.bad[i]&C.bad[i])return 0;}if(!(q[0]|q[1]))return 1;
 B xa,xc;for(int i=0;i<2;i++){xa[i]=q[i]&C.bad[i];xc[i]=q[i]&A.bad[i];}if(xa[0]|xa[1]|xc[0]|xc[1]){
  Sys u=A.q,v=C.q;for(int side=0;side<2;side++){auto &s=side?xc:xa;auto &sys=side?v:u;for(int j=0;j<2;j++)for(T b=s[j];b;b&=b-1){int z=64*j+__builtin_ctzll(b);Sys k;int t=ad(sys,z,&k);if(t<0)return false;if(t>0)sys=k;del(q,z);}}
  return branch(full(u),full(v),q);
 }
 int side=q[0]?0:1,z=64*side+__builtin_ctzll(q[side]);del(q,z);Sys t;int flag=ad(A.q,z,&t);assert(flag==1);if(branch(full(t),C,q))return true;if(eq)return false;flag=ad(C.q,z,&t);assert(flag==1);return branch(A,full(t),q);
}
inline void init(){if(inv[1])return;inv[1]=1;for(int a=2;a<p;a++)inv[a]=p-(long long)(p/a)*inv[p%a]%p;}
inline bool allow(std::array<signed char,128>const&slack,bool fast=false){
 init();Sys b;B ones{};int must=0,any=0;for(int i=0;i<127;i++){if(slack[i]<0)return false;if(slack[i]==0){Sys d;int v=ad(b,i+1,&d);if(v<0)return false;if(v>0)b=d;must++;}else if(slack[i]==1){set(ones,i+1);any++;}}
 if(!any)return true;if(fast){/* Safe prefix relaxation: never use expensive two-color search on weak small sets. */if(must<3||any<4)return true;
  if(b.rank<5)return true;
 }
 Exp u=full(b);return branch(u,u,ones,true);
}
}

~~~~~~


<a id="item-842a84534de8"></a>

### astra_max_plane/seven19_two_planes_check.py

~~~~~~py
"""Independent exact controls for the two-free-original-plane rank oracle. All 2187 possible three-dimensional demands checked against direct sums of pairs of the 11 actual plane traces, then seven-dimensional planted positives and forced-inconsistent negatives."""
from pathlib import Path
from itertools import combinations_with_replacement,product
from random import Random
from subprocess import run
from seven19_backbone_local import faces
import sys
def test(root):
 p=Path(root);p.mkdir(exist_ok=True,parents=True);cpp=p/'driver.cpp';cpp.write_text('#include <iostream>\n#include <string>\n#include "seven19_two_planes.hpp"\nusing namespace std;int main(){array<signed char,128>s{};string l;while(getline(cin,l)){if(l.empty())break;for(int i=0;i<127;i++)s[i]=2-(l[i]-\'0\');cout<<Native2::allow(s)<<"\\n";}}');exe=p/'driver';run(['c++','-O2','-std=c++17','-I'+str(Path(__file__).resolve().parent),str(cpp),'-o',str(exe)],check=True);f=faces();v=[[(h>>j)&1 for j in range(7)]for h in f];a=[[x+y for x,y in zip(u,w)]for u,w in combinations_with_replacement(v,2)];q=[];ans=[];rng=Random(82791)
 for d in product(range(3),repeat=7):q.append(''.join(map(str,d))+120*'0');ans.append(any(all(x<=y for x,y in zip(d,t))for t in a))
 for _ in range(300):
  normals=[[rng.randint(-3,4)for j in range(7)]for _ in range(2)];z=[sum(sum(x for i,x in enumerate(n)if s>>i&1)==1 for n in normals)for s in range(1,128)];q.append(''.join(str(rng.randint(0,i))for i in z));ans.append(True)
 for _ in range(80):
  z=[0]*127
  for i in range(7):z[2**i-1]=2
  u,v=rng.sample(range(7),2);z[(1<<u)+(1<<v)-1]=1;q.append(''.join(map(str,z)));ans.append(False)
 out=run([str(exe.resolve())],input='\n'.join(q)+'\n',text=True,capture_output=True,check=True);assert list(map(int,out.stdout.split()))==ans;print('PASS',len(q),'checked exact true and false two-hyperplane demand vectors')
if __name__=='__main__':test(sys.argv[1])

~~~~~~


<a id="item-1248590b8e5e"></a>

### astra_max_plane/seven19_twochange_pencils.py

~~~~~~py
"""For the three Hermite-nullity-2 pairs, a factored real quadratic must have homogenized symmetric rank at most two. All possible members of three pencils verified with symbolic exact arithmetic."""
from seven19_rowrigidity import *
import sympy as sp
from functools import reduce
def go(u,v):
 E=[e for k in range(3)for e in mon(6,k)];m=7-coverage+I[:,[u,v]].sum(axis=1);rows=[]
 for x,r in zip(X,m):
  for k in range(max(0,r)):
   for b in mon(6,k):rows.append([int(np.prod([comb(a,j)if a>=j and (a==j or h)else 0 for a,j,h in zip(e,b,x)]))for e in E])
 A,B=sp.Matrix(rows).nullspace();xs=sp.symbols('x0:6');H=[-1+sum(a*x for a,x in zip(l['a'],xs))for l in M];base=sp.Poly(H[u]*H[v],*xs);LA=sp.Matrix([base.coeff_monomial(e)for e in E]);D=A if A.rank()==1 and LA.row_join(A).rank()==2 else B
 def matrix(y):
  Z=sp.zeros(7,7)
  for h,e in zip(y,E):
   ix=[j for j,a in enumerate(e)for _ in range(a)]+[6]*(2-sum(e));i,j=ix
   if i==j:Z[i,j]+=2*h
   else:Z[i,j]+=h;Z[j,i]+=h
  return Z
 A=matrix(LA);B=matrix(D);U=sp.symbols('t');F=A+U*B;g=None;ex=[]
 for rows in combinations(range(7),3):
  for cols in combinations(range(7),3):
   h=sp.Poly(F.extract(rows,cols).det(),U,domain=sp.QQ)
   if h.is_zero:continue
   if g is None or sp.gcd(h,g).degree()<g.degree():ex.append((rows,cols,str(h.as_expr())))
   g=h if g is None else sp.gcd(g,h)
   if g.monic()==sp.Poly(U,U,domain=sp.QQ):break
  if g is not None and g.monic()==sp.Poly(U,U,domain=sp.QQ):break
 assert g is not None and sp.Poly(g,U).eval(0)==0
 roots=sp.Poly(g,U).all_roots();assert all(z==0 or (LA+z*D)[0]==0 for z in roots)
 if B.rank()<=2:assert D[0]==0
 print(u,v,'gcd',sp.factor(g.as_expr()),'rank_infty',B.rank(),'witness',ex,flush=True)
 for h in sp.solve(g.as_expr(),U):
  if h!=0:print('other',h,sp.factor(sum(c*reduce(lambda a,b:a*b,[x**k for x,k in zip(xs,e)],1)for c,e in zip(LA+h*D,E))),flush=True)
 if B.rank()<=2:print('infty',sp.factor(sum(c*reduce(lambda a,b:a*b,[x**k for x,k in zip(xs,e)],1)for c,e in zip(D,E))),flush=True)
if __name__=='__main__':
 for i,j in ((1,4),(1,5),(1,6)):go(i,j)

~~~~~~


<a id="item-c9b729871c66"></a>

### astra_max_plane/seven19_twofold_sources.py

~~~~~~py
"""All actual REAL 7D traces which become a true cut after two distinct edge contractions, not merely maximal ambient directions. Solve two-parameter arrangements exactly: every integer Boolean point imposes a line on the affine chart of lifts; strata are plane, line minus intersections, and rational line pairs. No quotient symmetry of a complete cover is assumed."""
from itertools import combinations
from functools import lru_cache
from math import gcd
from pathlib import Path
from collections import Counter
import sys
from seven19_double_fold import merged
from seven19_graph_transfer import E,forbidden_fold
CUBE=(1<<128)-2
cut=lambda a,b:sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1)
CUT={cut(a,b)for a,b in E}
@lru_cache(None)
def chart(e,f):
 blk=merged(e,f);rep=[q[-1]for q in blk];free=[(i,q[-1])for q in blk for i in q[:-1]];assert len(free)==2 and len(blk)==6
 diag=CUBE^cut(*e);diag&=CUBE^cut(*f);cm={cut(rep[a],rep[b])&diag:i for i,(a,b)in enumerate(combinations(range(6),2))};assert len(cm)==15
 geom={}
 for a,b in combinations(rep,2):
  lines={};base=0
  for s in range(1,128):
   A,B=[((s>>i)&1)-((s>>j)&1)for i,j in free];v=1-((s>>a)&1)-((s>>b)&1)
   if not A and not B:
    if not v:base|=1<<s
   else:
    if A<0 or A==0 and B<0:A,B,v=-A,-B,-v
    l=(A,B,v);lines[l]=lines.get(l,0)|(1<<s)
  H={base}|{base|x for x in lines.values()};points=set()
  for (A,B,C),(D,F,G)in combinations(lines,2):
   den=A*F-B*D
   if not den:continue
   nx=C*F-B*G;ny=A*G-C*D
   if den<0:den,nx,ny=-den,-nx,-ny
   h=gcd(gcd(den,abs(nx)),abs(ny));points.add((nx//h,ny//h,den//h))
  for x,y,den in points:
   h=base
   for(A,B,v),mask in lines.items():
    if A*x+B*y==den*v:h|=mask
   H.add(h)
  for h in H:
   t=h&diag;assert t==cut(a,b)&diag
   if h in geom:assert geom[h]==cm[t]
   geom[h]=cm[t]
 return geom,diag,cm
def all_for(g):
 gs=[v for i,v in enumerate(E)if g>>i&1];ch=[chart(e,f)for e,f in combinations(gs,2)];diag=[v[1]for v in ch];invalid=forbidden_fold(g)+diag;H=set().union(*(q.keys()for q,_,_ in ch));H.difference_update(CUT);H=[h for h in H if all(h&f for f in invalid)]
 # Independent recognition from the physical restriction (not simply provenance of arrangement).
 T={h:tuple(c.get(h&d,-1)for _,d,c in ch)for h in H};assert all(any(t>=0 for t in v)for v in T.values());assert all((q.get(h,-1)==v[j])for h,v in T.items()for j,(q,_,_)in enumerate(ch))
 return gs,T
def stats(src):
 for q in Path(src).read_text().splitlines():
  g,n,_=map(int,q.split())
  if n<6:continue
  gs,T=all_for(g);freq=Counter(sum(a>=0 for a in v)for v in T.values());print(g,n,len(T),max(freq),sorted(freq.items()),flush=True)
if __name__=='__main__':stats(sys.argv[1])

~~~~~~


<a id="item-f017ccb7583b"></a>

### astra_max_plane/seven19_twofold_sparse_dual.py

~~~~~~py
"""Matrix-free simultaneous first-/two-fold positive quotas and all 127 real points. A finite 2-parameter arrangement supplies every row with positive quotient credit; zero-credit rows are priced by independent full real original enumeration. No presumed input row is rated solely from its four-layer signature. To run: atlas, destination, graph masks; optionally supply selected original responders as H in a JSON seed file in place of an integer graph mask."""
from pathlib import Path
from itertools import combinations
import numpy as np,json,sys,subprocess,os
from scipy.optimize import linprog
from seven19_seed_price_replay import oracle,E,CUT
from seven19_direct_fold_conflict import reject
from seven19_twofold_sources import chart,CUBE
from seven19_full_axis_micro import high
from seven19_layers import signatures
from seven19_trigger_sources import gen
P=Path(__file__).resolve().parent;U=(1<<64)-1
def once(g,S,out,hpool,typ):
 gs=[v for i,v in enumerate(E)if g>>i&1];B=[CUT[e]for e in gs]+S;why=reject(gs,B);out=Path(out);out.mkdir(exist_ok=True,parents=True)
 if why:(out/'direct').write_text(json.dumps(dict(g=g,H=list(map(str,S)),why=why),separators=(',',':')));print('PASS immediate genuine local conflict',g,why,flush=True);return True
 F=oracle(B,gs);d0=[max(0,7-sum(h>>i&1 for h in B))for i in range(1,128)];L=19-len(B);eq={};six=[];pool=set();fkey={}
 for e in gs:
  di=CUBE^CUT[e];rep=[i for i in range(8)if i!=e[1]];cm={CUT[v]&di:v for v in combinations(rep,2)};old=[v for h in B if (v:=h&di)in cm];k=max(0,7-len(old))
  if k:six.append((di,set(cm),k))
  for h in old:
   f=cm[h];M,df,c=chart(e,f);q=max(0,7-sum((z&df)in c for z in B)); 
   if q:
    eq[df]=(df,set(c),q);pool.update(M);fkey[df]=(e,f)
 if six:pool.update(gen(gs)[1]) # first-stage full-cut responders have to be credited even where no second-stage quota is positive
 sets=six+list(eq.values());D=np.array(d0+[k for _,_,k in sets],'i4')
 highp=[v for v in hpool if all(v&f for f in F)];pool={v for v in pool if v not in CUT.values()and all(v&f for f in F)};hs=sorted(set(highp)|pool)
 H=np.array([[v&U,v>>64]for v in hs],'u8');X0=np.unpackbits(H.view('u1'),axis=1,bitorder='little')[:,1:];Geo=np.array([[(v&df)in cm for df,cm,k in sets]for v in hs],'u1');X=np.column_stack([X0,Geo]);K=len(D);scores=X@D;active=X[np.argsort(-scores,kind='stable')[:450]];z=Path(out);z.mkdir(exist_ok=True,parents=True);b=z.parent/('work-input-'+str(os.getpid()));exe=z.parent/'pricing-oracle'
 if not exe.is_file():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',exe],check=True)
 with b.open('w')as f:
  print(127,1,len(F),len(typ),file=f);print(*range(127),file=f);print(*range(8),file=f)
  for q in F:print(q&U,q>>64,file=f)
  for r in typ:print(*r,file=f)
 print(g,len(S),'positive needs',len(sets),'responders',len(pool),'physical subset',len(hs),flush=True)
 for it in range(165):
  a=linprog(np.r_[-D,L],np.c_[active,-np.ones(len(active))],np.zeros(len(active)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert a.success
  if a.fun>=-1e-9:print('OPEN',g,len(S),'fractional gross',flush=True);return False
  y=np.maximum(0,np.rint(a.x[:K]*200000)).astype('i4');goal=int(D@y);vx=X@y;bads=np.flatnonzero(vx*L>=goal)
  if len(bads):
   if not it%5:print(' opt',g,it,len(active),len(bads),round(a.fun,5),flush=True)
   ix=bads[np.argsort(-vx[bads],kind='stable')[:55]];active=np.vstack([active,X[ix]]);continue
  yp=z/'yp';yp.write_text(' '.join(map(str,[L,goal,64,*y[:127]]))+'\n');ym=z/'ym';subprocess.run([exe,b,yp,ym],stderr=subprocess.DEVNULL,check=True);V=[int(v[1])+(int(v[2])<<64)for l in ym.read_text().splitlines()for v in[l.split()]]
  if not V:
   obj=dict(g=g,H=list(map(str,S)),L=L,goal=goal,y=y[:127].tolist(),quotas=[[str(df),k,int(w)]for (df,cm,k),w in zip(sets,y[127:])if w]);(z/'cert').write_text(json.dumps(obj,separators=(',',':')));print('PASS global complete twofold plus original integer feasibility certificate',g,len(S),it,flush=True);return True
  V0=np.array([[v>>i&1 for i in range(1,128)]+[int((v&df)in cm)for df,cm,k in sets]for v in V],'u1');active=np.vstack([active,V0])
 print('discovery unfinished',g,flush=True);return False
def go(out,*jobs):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);H=high(24)-set(CUT.values());T=sorted({a for rr in signatures().values()for a in rr})
 for spec in jobs:
  if spec.isdigit():g=int(spec);S=[];tag=spec
  else:v=json.loads(Path(spec).read_text());g=v['g'];S=[int(h)for h in v['H']];tag=Path(spec).stem
  if not (out/tag/'cert').exists() and not (out/tag/'direct').exists():once(g,S,out/tag,H,T)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-ee0ffc98213b"></a>

### astra_max_plane/seven19_typed_cg.py

~~~~~~py
"""Integer moment intervals: traces of a fixed signature multiset have a common residue; take the round-inside of signed native excess layer bounds. Unlike plain Walsh inequalities this exploits integrality even in the fractional relaxation."""
from functools import cache
from itertools import combinations
import numpy as np
@cache
def features():
 X=np.arange(1,128);ly=np.array([min(x.bit_count(),8-x.bit_count())-1 for x in range(1,128)]);ss=np.array([[1-2*((s&w).bit_count()%2)for s in range(1,128)]for w in range(1,128)],dtype=np.int16);E=list(combinations(range(8),2));pieces=[np.ones(127,dtype=np.int16)]+[(ly==i).astype(np.int16)for i in range(4)]+[((ly%2)==i).astype(np.int16)for i in range(2)]
 pairs=[np.array([((s>>i)^(s>>j))&1 for s in range(1,128)],dtype=np.int16)for i,j in E]; pieces.extend(pairs);out=[]
 for v in pieces:
  for z in ss:
   if np.any(z*v):out.append(z*v)
 return np.array(out,dtype=np.int16),ly
def build(bits,types,quot,rg,ex):
 from seven_graph_joint_price import rowvals
 psi,ly=features();n=len(bits);res=[];rhs=[];seen=set();start=np.asarray(rg,dtype=np.int64);stop0=psi@start;lo=stop0.copy();hi=stop0.copy()
 for t,m0 in enumerate(ex):
  lo+=int(m0)*psi[:,ly==t].min(axis=1);hi+=int(m0)*psi[:,ly==t].max(axis=1)
 # price exact all individual scores in moderate batches
 for begin in range(0,len(psi),72):
  Y=psi[begin:begin+72];a=np.array([rowvals(bits,z).astype(np.int16)for z in Y]);b0=np.zeros(len(Y),dtype=np.int64);top=b0.copy();d=np.zeros(len(Y),dtype=np.int64)
  for j,c in enumerate(quot):
   J=types==j;mn=a[:,J].min(axis=1);a[:,J]-=mn[:,None];b0+=c*mn;top+=c*a[:,J].max(axis=1);d=np.gcd(d,np.gcd.reduce(a[:,J],axis=1))
  rawL=lo[begin:begin+len(Y)]-b0;rawH=hi[begin:begin+len(Y)]-b0
  for j in np.flatnonzero(d>1):
   h=d[j];l=int(-((-rawL[j])//h));u=int(rawH[j]//h)
   if l>u:return [np.zeros(n,dtype=np.int8)],[-1]
   if (rawL[j]%h==0 or l<=0)and(rawH[j]%h==0 or u*h>=top[j]):continue
   v=a[j]//h
   if v.max()>126:continue
   v=v.astype(np.int8)
   if l>0 and rawL[j]%h:
    k=(int(-l),(-v).tobytes())
    if k not in seen:res.append(-v);rhs.append(-l);seen.add(k)
   if u*h<top[j] and rawH[j]%h:
    k=(int(u),v.tobytes())
    if k not in seen:res.append(v);rhs.append(u);seen.add(k)
 return res,rhs

~~~~~~


<a id="item-7fcdc874206c"></a>

### astra_max_plane/seven19_walsh.py

~~~~~~py
"""Sharp layer and joint-complement Walsh filters for the exact-seven on 127 native cuts. These are necessary conditions until every branch is closed."""
from seven19_layers import signatures,solve
from verify_seven17_nocut import *
import sys
cutrow=(0,0,0,0,0,0,1,1)
def screen(p,H,Y):
 F={s:{tuple(v[1:])for v in vs}for s,vs in H.items()};keep=[]
 for ind,(counts,e)in enumerate(Y):
  v=[a for a,n in counts for j in range(n)];ev=e[1]+e[3];od=e[0]+e[2];E=sum(e);na=v.count(A0);nd=v.count(D0);X=na-nd;rr=[a for a in v if a not in(A0,D0)]
  ok=False
  for yy in product(*[{f8(x)for x in F[t]}for t in rr]):
   fs=[f8(A)]*na+[f8(D)]*nd+[f8(cutrow)]*p+list(yy)
   if sum(x[0]for x in fs)!=ev-od-7:continue
   L=sum(x[1]for x in fs);Hh=sum(x[2]for x in fs)
   if all(L+h-l<=ev and Hh+l-h>=-od for m,l,h in fs):ok=True;break
  if not ok:continue
  ok=False
  for yy in product(*[{tuple(sorted(ft(x),reverse=True))for x in F[t]}for t in rr]):
   vals=[sum(a)for a in zip(*yy)]if yy else [0]*70;best=0;S=0
   for j,h in enumerate(vals,1):
    S+=h
    if S>=j*(41-E):best=max(best,(S+j*(7+E))//48)
   if best>=X:ok=True;break
  if ok:keep.append((ind,rr,na,nd,e))
 print('after orientation-free',[(j,na,nd,e,len(rr))for j,rr,na,nd,e in keep],flush=True);return F,keep
if __name__=='__main__':
 p=int(sys.argv[1]);H=signatures();Y=[];solve(p,H,Y);F,K=screen(p,H,Y)

~~~~~~


<a id="item-47931f6ee7fa"></a>

### astra_max_plane/seven19_walsh_fast.cpp

~~~~~~cpp
#include<bits/stdc++.h>
using namespace std;using A=array<int,4>;struct R{A v;int ft,l,h,minh,maxl,ar[70],pa[35],D,id;};vector<R>T;vector<A>mx;A weights{660,5,184,243},need;int p;vector<pair<int,int>>sol;long long visited,profile,passed8,passed4,passedP;int aid=-1,did=-1;
void visit(A a){profile++;int ev=a[1]+a[3],od=a[0]+a[2],E=ev+od,l=0,h=0,m=0,na=0,nd=0;for(auto[i,n]:sol){auto&r=T[i];l+=n*r.l;h+=n*r.h;m+=n*r.ft;if(i==aid)na=n;if(i==did)nd=n;}if(m!=ev-od-7)return;for(auto[i,n]:sol){auto&r=T[i];if(l-r.l+r.minh>ev||h-r.h+r.maxl<-od)return;}passed8++;if(na>nd){auto bound=[&](bool pair){int best=0;for(int j=0;j<(pair?35:70);j++){int v=0;for(auto[i,n]:sol)if(i!=aid&&i!=did)v+=n*(pair?T[i].pa[j]:T[i].ar[j]);int c=pair?14+2*ev:7+E;if(v>=(j+1)*(48-c))best=max(best,(v+(j+1)*c)/48);}return best>=na-nd;};if(!bound(false))return;passed4++;if(!bound(true))return;}else passed4++;passedP++;for(int u:a)cout<<u<<' ';cout<<"|";for(auto[i,n]:sol)cout<<' '<<T[i].id<<':'<<n;cout<<'\n';}
void dfs(int j,int r,A a,int d){visited++;for(int k=0;k<4;k++)if(a[k]+r*mx[j][k]<0)return;auto&v=T[j];int low=j+1==T.size()?r:0,hi=v.D?min(r,d/v.D):r;for(int n=low;n<=hi;n++){A b=a;for(int k=0;k<4;k++)b[k]+=n*v.v[k];if(n)sol.push_back({j,n});if(j+1==T.size()){if(*min_element(b.begin(),b.end())>=0)visit(b);}else dfs(j+1,r-n,b,d-n*v.D);if(n)sol.pop_back();}}
int main(int ac,char**av){p=atoi(av[1]);ifstream f(av[2]);int D=-2023+2940*p;int id=0;R a;while(f>>a.v[0]>>a.v[1]>>a.v[2]>>a.v[3]>>a.ft>>a.l>>a.h>>a.minh>>a.maxl){for(int &v:a.ar)f>>v;for(int &v:a.pa)f>>v;a.D=8820-inner_product(a.v.begin(),a.v.end(),weights.begin(),0);a.id=id++;if(a.D<=D){if(a.v==A{3,12,21,12})aid=T.size();if(a.v==A{0,6,24,18})did=T.size();T.push_back(a);}}mx.resize(T.size());for(int j=T.size();j-->0;){mx[j]=T[j].v;if(j+1<T.size())for(int k=0;k<4;k++)mx[j][k]=max(mx[j][k],mx[j+1][k]);}A base{2,12,30,20},layers{8,28,56,35},rem;for(int j=0;j<4;j++)rem[j]=p*base[j]-7*layers[j];dfs(0,19-p,rem,D);cerr<<p<<" visits "<<visited<<" signature profiles "<<profile<<" after eight/six "<<passed8<<" pure fours "<<passed4<<" paired fours "<<passedP<<"\n";}

~~~~~~


<a id="item-2236f6a9f995"></a>

### astra_max_plane/seven19_walsh_rounding.py

~~~~~~py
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

~~~~~~


<a id="item-2b192fd24509"></a>

### astra_max_plane/seven19_walsh_tables.py

~~~~~~py
from seven19_walsh import *
from itertools import accumulate
def main(path):
 H=signatures();C=sorted(H,key=lambda s:sum(x*y for x,y in zip(s,weight)));N=0
 with open(path,'w')as f:
  for s in C:
   V=[v[1:]for v in H[s]];W=[f8(v)for v in V];assert len({u[0]for u in W})==1
   a4=[list(accumulate(sorted(ft(v),reverse=True)))for v in V];p4=[list(accumulate(sorted((u[0]+u[1]for u in zip(ft(v)[:35],ft(v)[35:])),reverse=True)))for v in V];fs=list(map(max,zip(*a4)));gp=list(map(max,zip(*p4)));print(*s,W[0][0],min(u[1]for u in W),max(u[2]for u in W),min(u[2]for u in W),max(u[1]for u in W),*fs,*gp,file=f)
 print('total',len(C),flush=True)
if __name__=='__main__':main(sys.argv[1])

~~~~~~


<a id="item-02124b34029a"></a>

### astra_max_plane/seven19_warm.py

~~~~~~py
"""Incremental LP discovery only. No solver-dependent conclusion is a proof: all proposed inequalities undergo a separate INTEGER all-directions evaluation."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize._highspy._core import _Highs,kHighsInf,HighsModelStatus
class Warm:
 def __init__(self,n):
  self.n=n;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex')
  h.addVars(n,np.zeros(n),np.full(n,kHighsInf));h.addRow(1.,1.,137,np.arange(137,dtype='i4'),np.ones(137))
 def change(self,c):
  assert len(c)==self.n;self.h.changeColsCost(self.n,np.arange(self.n,dtype='i4'),np.ascontiguousarray(c,dtype=np.float64))
 def rows(self,X,e=0):
  if not len(X):return
  a=np.zeros((len(X),self.n));a[:,:137]=X;a[:,137+e]=-1;A=csr_matrix(a);self.h.addRows(len(X),np.full(len(X),-kHighsInf),np.zeros(len(X)),A.nnz,A.indptr,A.indices,A.data)
 def solve(self):
  self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal;return self.h.getObjectiveValue(),np.asarray(self.h.getSolution().col_value)
class Primal:
 def __init__(self,nrole):
  self.n=137+nrole;self.m=nrole;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.setOptionValue('simplex_strategy',1);h.addRows(self.n,np.zeros(self.n),np.r_[np.full(137,kHighsInf),np.zeros(nrole)],0,np.empty(self.n+1,'i4')*0,np.empty(0,'i4'),np.empty(0));h.addCol(1,0,kHighsInf,137,np.arange(137,dtype='i4'),np.ones(137))
 def change(self,req,roles):
  lb=np.r_[req,roles].astype(float);ub=np.r_[np.full(137,kHighsInf),roles].astype(float);[self.h.changeRowBounds(j,float(a),float(b)) for j,(a,b) in enumerate(zip(lb,ub))]
 def cols(self,X,r=0):
  if not len(X):return
  a=np.zeros((len(X),self.n));a[:,:137]=X;a[:,137+r]=1;C=csr_matrix(a);self.h.addCols(len(X),np.zeros(len(X)),np.zeros(len(X)),np.full(len(X),kHighsInf),C.nnz,C.indptr,C.indices,C.data)
 def solve(self):
  self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal;d=np.array(self.h.getSolution().row_dual);return self.h.getObjectiveValue(),np.r_[d[:137],-d[137:]]

~~~~~~


<a id="item-2bbcb22e13a6"></a>

### astra_max_plane/seven19_warm_bounds.py

~~~~~~py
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

~~~~~~


<a id="item-dab50fc2ea0a"></a>

### astra_max_plane/seven19_y221_complete_replay.py

~~~~~~py
"""Cold replay of the seven-dimensional Y(2,2,1) obstruction; physical normalized native directions may be reused as an optional speed-up. Default regenerates them from original 7D Cramer catalogue and 6,414 admissible frequency profiles. Does not use any discovery LP or intermediate results. Large temporary atlas kept only once. Upper bound 13 on the 4D quotient is a previously proved input; its standalone cold checker is explicitly linked in the proof."""
from pathlib import Path
import numpy as np,subprocess,sys,os
from seven19_backbone_input_cold import prepare
P=Path(__file__).resolve().parent;C=P/'certificate_examples';cent=[316,443,505,507,628,637,641,642,643,654,655,686,687,691,692,693,699,705,706,873,938]
def run(dr,reuse=None):
 r=Path(dr).resolve();r.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(args,log=None):
  q=subprocess.run(list(map(str,args)),cwd=r,env=env,text=True,stdout=subprocess.PIPE,check=True);print(q.stdout,end='',flush=True)
  if log:(r/log).write_text(q.stdout)
  return q.stdout
 def exe(name,src):
  x=r/name;cm(['c++','-O3','-std=c++17',P/src,'-o',x]);return x
 if reuse is None:
  from seven19_five_graph_replay import run as original
  from seven19_triple_loss_input import run as setup
  original(r,[]);tab=r/'walsh-q';sp=r/'p5spectra';oi=r/'orient.in';setup('Y',tab,sp,oi);atlas=r/'Y.atlas';cm([exe('orient','seven19_fourteen_geometry.cpp'),oi,atlas])
 else:atlas=Path(reuse).resolve()
 c4=r/'four-catalog';cm([sys.executable,P/'four16_highcut_catalog.py',c4]);cat=c4/'catalog';model=r/'internal';model.mkdir(exist_ok=True);assert not list(model.glob('live*.npy'))
 first=exe('native','seven19_matching_verify.cpp');raw=cm([first,atlas,C/'seven19_Y221_backbone206.txt'],'first.log');assert 'minimum integer separation 507'in raw and 'uncovered canonical centers '+' '.join(map(str,cent))in raw
 prepare('Y',atlas,cat,model,13);out=cm([exe('three-local','seven19_backbone_local.cpp'),model,*cent],'three.log');assert out.count('counted 688900')==21 and sum(len(np.fromfile(model/f'local{j}.i32','<i4'))for j in cent)==33712
 cm([sys.executable,P/'seven19_fourfold_local.py',model]);out=cm([exe('four-local','seven19_fourfold_local.cpp'),model,'local',*cent],'four.log');expected=[0,0,0,0,0,0,0,16,0,0,0,2,2,0,6,1,0,2,0,0,2];Q=[]
 for j,n in zip(cent,expected):
  ls=np.fromfile(model/f'local4raw_{j}.i32',dtype='<i4');assert len(ls)==n;Q.extend((j,int(i)//830,int(i)%830)for i in ls)
 ep=r/'all-endpoints';ep.write_text(''.join('%d %d %d\n'%q for q in sorted(Q)));assert ep.read_bytes()==(C/'seven19_Y221_terminal31.txt').read_bytes();cm([exe('independent-four','seven19_fourfold_independent.cpp'),model,*cent],'independent-four.log');out=cm([first,atlas,C/'seven19_Y221_terminal29.txt',ep],'terminal.log');assert '31 of 31'in out and 'gap 11043'in out
 print('PASS: with the Y(2,2,1) tree plus two isolated augmented labels as its entire true-cut graph, a seven-dimensional 19-plane 7-cover is impossible.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-652ef31dca6d"></a>

### astra_max_plane/seven19_z3_native_probe.py

~~~~~~py
"""Independent constructive/UNSAT-probe using native libz3 finite-domain pseudo-Boolean constraints. Raw SAT solutions are rechecked on original points; UNSAT is a pointer to future independently replayable proof, not by itself counted as a closed published graph."""
import ctypes as c, json,sys,time,re
from pathlib import Path
import numpy as np
from seven19_bulk_orbit_prices import get
class SMT:
 def __init__(self):
  self.lib=L=c.CDLL('/lib/x86_64-linux-gnu/libz3.so.4')
  for nm,args,t in [('Z3_mk_config',[],c.c_void_p),('Z3_mk_context',[c.c_void_p],c.c_void_p),('Z3_eval_smtlib2_string',[c.c_void_p,c.c_char_p],c.c_char_p)]:
   f=getattr(L,nm);f.argtypes=args;f.restype=t
  self.ctx=L.Z3_mk_context(L.Z3_mk_config())
 def call(self,s):return self.lib.Z3_eval_smtlib2_string(self.ctx,s.encode()).decode()
def eval_(j,orig,sec,variant):
 J=get(j);k=json.loads((Path(j).parent/'ids').read_text()).index(orig);e,pr=J['profiles'][k];o=[np.asarray(J['options'][str(i)],dtype=np.int16)for i,n in pr];W=np.concatenate(o);q=np.array([n for i,n in pr]);G=np.concatenate([np.full(len(v),i,dtype=int)for i,v in enumerate(o)]);D=np.array(J['target']);P=len(J['layers']);A=np.c_[W,-W[:,:P]].T;d=np.r_[D,-D[:P]-np.array(e)[J['layers']]];U=q[G].copy();inds=[np.where(G==i)[0]for i in range(len(q))]
 assert P==127 and J['point_groups']==[[i]for i in range(1,128)]
 for it in range(4):
  M=np.stack([A[:,ix[U[ix]>0]].max(axis=1)for ix in inds],axis=1);budget=M@q-d;assert min(budget)>=0;H=U.copy()
  for vv,row,room in zip(M,A,budget):
   z=vv[G]-row;U=np.minimum(U,np.where(z>0,room//np.maximum(1,z),100))
  if np.array_equal(H,U):break
 ok=U>0;A=A[:,ok];G=G[ok];U=U[ok];ii=[np.where(G==g)[0]for g in range(len(q))];m=len(U);serial=0;vs=[];out=[f'(set-option :timeout {int(sec*1000)})','(set-option :sat.threads 1)',f'(set-option :sat.random_seed {variant+7})','(set-logic QF_FD)']
 for cap in U:
  ql=[]
  for a in range(cap):
   name='a'+str(serial);serial+=1;out.append(f'(declare-const {name} Bool)')
   if a:out.append(f'(assert (=> {name} {ql[-1]}))')
   ql.append(name)
  vs.append(ql)
 def pb(terms,req,equal=False):
  if not terms:assert req==0;return
  co,nn=zip(*terms)
  if all(x==1 for x in co):
   if equal:out.append(f'(assert ((_ at-most {req}) {" ".join(nn)}))')
   if req>0:out.append(f'(assert ((_ at-least {req}) {" ".join(nn)}))')
  else:out.append(f'(assert ((_ {"pbeq"if equal else "pbge"} {req} {" ".join(map(str,co))}) {" ".join(nn)}))')
 for g,ids in enumerate(ii):pb([(1,l)for a in ids for l in vs[a]],int(q[g]),True)
 Z={}
 for col,r in zip(A,d):
  mn=np.array([col[ind].min()for ind in ii]);r=int(r-mn@q);coef=col-mn[G]
  if r<=0:continue
  z=np.gcd.reduce(coef);r=(r+z-1)//z;coef=np.minimum(coef//z,r);ky=coef.astype(np.int16).tobytes();Z[ky]=max(r,Z.get(ky,0))
 for ky,r in Z.items():
  co=np.frombuffer(ky,dtype=np.int16);pb([(int(co[a]),l)for a in np.flatnonzero(co)for l in vs[a]],int(r))
 ctx=SMT();stmt='\n'.join(out);print('native origin',orig,'typed orientations',m,'unary vars',serial,'PB',len(Z),'bytes',len(stmt),flush=True);t=time.monotonic();z=ctx.call(stmt+'\n(check-sat)');print('Z3',orig,z.strip(),'elapsed',round(time.monotonic()-t,2),flush=True)
 if z.strip()=='sat':
  raw=ctx.call('(get-value ('+' '.join(l for a in vs for l in a)+'))');res={l:b=='true'for l,b in re.findall(r'\((a\d+) (true|false)\)',raw)};v=np.array([sum(res[n]for n in h)for h in vs]);assert np.min(A@v-d)>=0 and all(v[y].sum()==q[g]for g,y in enumerate(ii));X=W[ok,:P].T@v+7-D[:P];assert min(X)>=7;print('REAL hitting array',X.tolist(),flush=True);p=Path(j).parent/f'native-actual-{orig}.json';p.write_text(json.dumps(dict(ids=np.flatnonzero(v).tolist(),values=v[v!=0].tolist(),hits=X.tolist())))
if __name__=='__main__':eval_(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])if len(sys.argv)>4 else 0)

~~~~~~


<a id="item-4243ea9c8d83"></a>

### astra_max_plane/seven_19_highcut_replay.py

~~~~~~py
"""Verify 53 high-cut graphs for the unresolved (7,7,19). Rebuild the fixed graph, cut restrictions, full above-threshold native real incidence, partial search trees, and all integer dual prices. scipy is used nowhere in the final three proofs."""
from pathlib import Path
import sys,subprocess,numpy as np,gzip,json,os,tempfile
from itertools import combinations
from seven_variable_dual import verify
P=Path(__file__).resolve().parent;C=P/'certificate_examples'/'seven_19_highcuts';nativecode=P/'seven_graph_fiber_general.cpp'
def main(work):
 w=Path(work).resolve();w.mkdir(parents=True,exist_ok=True)
 def exe(n,src,flags=()):
  d=w/n;subprocess.run(['c++','-O3','-std=c++17',*flags,str(P/src),'-o',d],check=True);return d
 cb=exe('cramer','seven19_cramer_catalog.cpp');subprocess.run([cb,P/'seven_augmented_orbits.tsv'],check=True)
 gbin=exe('graphs','seven_cut_graphs_k7.cpp');gfile=w/'graphs';gfile.write_bytes(subprocess.check_output([gbin]));edges=list(combinations(range(8),2));gg=[(int(a),int(p))for a,p,tr in (l.split()for l in gfile.read_text().splitlines())if int(p)>=11];assert len(gg)==53
 eng=exe('space','seven_graph_fiber_general.cpp');f=open(gfile);res=subprocess.check_output([eng,'11','13','50000','0','1',w/'unexpected','7','19'],stdin=f).decode();(w/'native.log').write_text(res);proved={int(l.split()[1])for l in res.splitlines()if l.split()[4]=='no'};assert not any(' yes 'in l for l in res.splitlines());print('native',len(proved),'of',len(gg),flush=True)
 pric=exe('pricing','seven_priced_columns.cpp');mpi=1524;file=w/'cols'
 with file.open('wb')as f:subprocess.run([pric,'write',P/'seven_augmented_orbits.tsv',str(mpi)],check=True,stdout=f)
 sub=subprocess.Popen([pric,'query',file,str(mpi)],stdin=-1,stdout=-1,text=True);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28;cat=np.memmap(file,mode='r',dtype=dt)
 # byte-table exact linear forms. Round nowhere. Check integer scores bounded below signed-32 limit by each nonnegative y sum.
 import ctypes
 lib=ctypes.CDLL(str(exe('price.so','seven_byte_price.cpp',('-shared','-fPIC')))).seven_price;lib.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3;T=np.unpackbits(np.arange(256,dtype=np.uint8).reshape(-1,1),axis=1,bitorder='little').astype('int32').T
 with gzip.open(C/'native_prices.json.gz','rt')as h:props=json.load(h)
 for g,p in gg:
  if g in proved:continue
  assert str(g)in props;weights=np.array(props[str(g)],dtype=np.int32);ec=[(a,b)for j,(a,b)in enumerate(edges)if g>>j&1];t=19-p;r=np.array([max(0,7-sum(((s>>a)^(s>>b))&1 for a,b in ec))for s in range(1,128)])
  sub.stdin.write(f'{g} 7 19\n');sub.stdin.flush();lb,n,all=map(int,sub.stdout.readline().split());assert all==1;idx=np.fromstring(sub.stdout.readline(),dtype=int,sep=' ');assert len(idx)==n;A=np.ascontiguousarray(cat[idx]['h']).view(np.uint8).reshape(n,16)
  for y in weights:
   assert y.min()>=0 and y.sum()<2**30;tab=np.ascontiguousarray(np.r_[0,y].astype(np.int32).reshape(16,8)@T);s=np.empty(len(A),dtype=np.int32);lib(len(A),A.ctypes.data,tab.ctypes.data,s.ctypes.data);M=int(s.max());D=int(r@y)
   if D>t*M:proved.add(g);break
   Z=s>=D-(t-1)*M;A=A[Z];idx=idx[Z]
  if g in proved:continue
  print('pack reconstructed',g,len(A),flush=True);fn=w/f'g{g}.npz';np.savez_compressed(fn,remainder=t,req=r,v=cat[idx]['v'],bits=A,weights=weights,complete=True)
  env=dict(os.environ,SEVEN_IGNORE_CHARGE='1');subprocess.run([sys.executable,P/'seven_pack_cp_input.py',w,fn],check=True,env=env);verify(w/f'g{g}.dat',C/f'g{g}.nocharge.json.gz');proved.add(g)
 assert len(proved)==len(gg);print('all 53 high graphs excluded; no assertion about 2..10 cuts')
if __name__=='__main__':main(sys.argv[1])

~~~~~~


<a id="item-bb0dcd4adf19"></a>

### astra_max_plane/verify_sparse_residue_core.py

~~~~~~py
"""All simple labelled graphs through n=6, girth>2r; enumerate all mod 2 or mod 3 edge flows of weight <=r and confirm distinct syndromes. Also true physical sharpness examples for r=2,3,4."""
from itertools import combinations,product
from collections import Counter
def girth(N,E):
 d=N+1;adj=[[]for _ in range(N)]
 for u,v in E:adj[u].append(v);adj[v].append(u)
 for s in range(N):
  q=[s];t=[-1]*N;parent=[-1]*N;t[s]=0
  for u in q:
   for v in adj[u]:
    if t[v]<0:t[v]=t[u]+1;parent[v]=u;q.append(v)
    elif parent[u]!=v and parent[v]!=u:d=min(d,1+t[u]+t[v])
 return 1000 if d>N else d
def audit(N=6):
 c=Counter()
 for n in range(2,N+1):
  allE=list(combinations(range(n),2))
  for mask in range(1<<len(allE)):
   ed=[e for j,e in enumerate(allE)if mask>>j&1];g=girth(n,ed)
   for r in (1,2,3):
    if 2*r>=g:continue
    for p in (2,3):
     sy=set()
     for j in range(min(r,len(ed))+1):
      for F in combinations(ed,j):
       for row in product(range(1,p),repeat=j):
        b=[0]*n
        for (u,v),a in zip(F,row):b[u]=(b[u]+a)%p;b[v]=(b[v]-a)%p
        b=tuple(b);assert b not in sy,(n,ed,r,p,b);sy.add(b)
     c[r,p]+=len(sy)
 print('all sparse syndromes unique, count summed with graph multiplicity:',dict(c),flush=True)
 for r in (2,3,4):
  n=2*r;c=[1 if i%2==0 else -1 for i in range(n)]+[2,2]
  for start in (0,1):
   pairs=[((start+i)%n,(start+i+1)%n)for i in range(0,n,2)];b=[c[u]+c[v]for u,v in pairs]+c[-2:];assert b==[0]*r+[2,2]
  print('true two-matchings sharp endpoint girth',n,flush=True)
if __name__=='__main__':
 import sys;audit(int(sys.argv[1])if len(sys.argv)>1 else 6)

~~~~~~
