# 七维七重：已排分支与开放边界：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-a059cda8c392"></a>

### astra_max_plane/seven19_adaptive_eight.py

~~~~~~py
"""Adaptive rigorous eight-cut source tree. Positive pricing is an optional terminal at any vertex, never a reason to exclude on unsuccessful solver exit. The replay follows both arrangements and independent Cramer half-grid frontiers at each nonterminal."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import hashlib,json,sys,shutil
import seven19_expand_twofold as Q
from seven19_grid_twofold_checker import chart as bounded,check
from seven19_seed_price_replay import E,CUT
from seven19_direct_fold_conflict import reject
def canon(g):
 ed={v for i,v in enumerate(E)if g>>i&1};per=[]
 for p in permutations(range(8)):
  if {tuple(sorted((p[a],p[b])))for a,b in ed}==ed:
   u=[0]
   for i in range(7):u +=[v|1<<p[i]for v in u]
   per.append([min(v,255^v)for v in u])
 @lru_cache(None)
 def inds(v):return [sum(1<<mp[i]for i in range(1,128)if v>>i&1)for mp in per]
 def can(S):return min(tuple(sorted(z))for z in zip(*(inds(v)for v in S)))if S else ()
 return can
def key(S):return 'root'if not S else hashlib.sha256(json.dumps(S).encode()).hexdigest()[:24]
def go(mode,gg,folder,work,depth=4):
 g=int(gg);level=int(depth);cert=Path(folder);z=Path(work);z.mkdir(exist_ok=True,parents=True);(z/'pricing').mkdir(exist_ok=True);cert.mkdir(exist_ok=True,parents=True)
 assert mode in ('solve','replay','frontier');G=[v for i,v in enumerate(E)if g>>i&1];assert len(G)==8;B=[CUT[e]for e in G];can=canon(g);seen=set();cnt={};orig=Q.chart;Q.chart=orig if mode=='solve'else bounded
 if mode=='solve':
  import seven19_twofold_sparse_dual as D
  H=D.high(24)-set(CUT.values());types=sorted({a for rr in D.signatures().values()for a in rr})
 rounds={()};unresolved=set();replayed=0;pruned=0
 for t in range(level+1):
  nx=set();cc=[0]*5
  for S in sorted(rounds):
   assert can(S)==S;ident=key(S);f=cert/(ident+'.json');sf=z/'pricing'/ident
   w=reject(G,B+list(S))
   if w:cc[0]+=1;continue
   if mode=='solve' and S and not f.is_file() and not (sf/'fractional-open').exists():
    ok=D.once(g,list(S),sf,H,types)
    if ok:shutil.copyfile(sf/('cert'if(sf/'cert').exists()else'direct'),f)
    else:(sf/'fractional-open').touch()
   if f.is_file():
    o=json.loads(f.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
    assert 'why'not in o
    if mode=='replay':
     check(f,z/'native'/ident)
    cc[1]+=1;replayed+=1;continue
   C=Q.system(g,S)
   if mode=='replay':
    Q.chart=orig;C2=Q.system(g,S);Q.chart=bounded
    assert C==C2
   if C is None or C and not C[0]:cc[0]+=1;continue
   if C==[] or t==level:unresolved.add(S);cc[2]+=1;continue
   q,e,ff,cols=C;cc[3]+=len(cols)
   for h in cols:nx.add(can(S+(h,)))
  cc[4]=len(nx);cnt[t]=cc
  print('ADAPTIVE',mode,g,'level',t,'nodes',len(rounds),'geometry, price, unresolved, labelled next, orbit next',cc,flush=True)
  rounds=nx
  if not rounds:break
 print('ADAPTIVE total',g,len(unresolved),'unsettled,',replayed,'original seven-dimensional terminal prices; has complete proof?',not unresolved,flush=True)
 if mode=='replay':assert not unresolved
 if mode=='solve':(z/'status.json').write_text(json.dumps(dict(g=g,remaining=[list(map(str,s))for s in sorted(unresolved)],counts=cnt),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-1b6a73cfc457"></a>

### astra_max_plane/seven19_adaptive_first.py

~~~~~~py
"""Adaptive source enumerator for p=6,7. Initially enough genuine first-fold responders for the sparsest edge;
then choose an actually deficient known first- or second-fold in the fixed prefix. At least one further normal-form
physical noncut row pays it. A twofold response may be repeated: do not suppress candidate masks already chosen.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import shutil,json,sys
from seven19_adaptive_eight import canon,key
from seven19_first_grid_check import heads,get
from seven19_direct_fold_conflict import reject
from seven19_seed_price_replay import oracle,CUT,E,cube
from seven19_grid_twofold_checker import blocks,maskclass,maximal_sources,wedges,check
from seven19_expand_twofold import extreme
from seven19_twofold_sources import chart
from seven19_trigger_sources import gen
def system(g,S,meth):
 G=[e for j,e in enumerate(E)if g>>j&1];B=[CUT[e]for e in G]+list(S);F=oracle(B,G);menu={}
 for e in G:
  d=cube^CUT[e];V=blocks(d);anc=[p[0]for p in V];cm={CUT[ij]&d:ij for ij in combinations(anc,2)};old=[v for h in B if (v:=h&d)in cm];k=7-len(old)
  if k>0:menu[d]=(1,e,None,d,cm,k)
  for v in old:
   f=cm[v];df=d&(cube^CUT[f]);ma=maskclass(df);k=7-sum((h&df)in ma for h in B)
   if k>0:menu[df]=(2,e,f,df,ma,k)
 if not menu:return ()
 answer=[]
 for dim,e,f,df,cm,k in menu.values():
  if meth=='grid':pool={h for h in maximal_sources(df)if extreme(h)}
  elif dim==2:pool={h for h in chart(e,f)[0]if extreme(h)}
  else:pool={h for h in firsts(g)if extreme(h)}
  pool=(pool|wedges())-set(CUT.values());nxt=[h for h in pool if(h&df)in cm and all(h&v for v in F)]
  answer.append((len(nxt),-k,df,sorted(nxt)))
 return min(answer,key=lambda a:a[:3])
@lru_cache(None)
def firsts(g):
 G=[e for j,e in enumerate(E)if g>>j&1];return set(gen(G)[1])
def go(mode,gg,certs,work,heads_src=None,depth=5):
 g=int(gg);z=Path(work);level=int(depth);z.mkdir(exist_ok=True,parents=True);p=z/'pricing';p.mkdir(exist_ok=True);certs=Path(certs);certs.mkdir(exist_ok=True,parents=True);G=[e for j,e in enumerate(E)if g>>j&1];assert len(G)in(6,7)
 B=[CUT[e]for e in G];can=canon(g);rounds=heads(g)
 if heads_src and heads_src!='-':
  src=Path(heads_src);S0={tuple(map(int,o['H']))for ff in src.glob('*.json')for o in[json.loads(ff.read_text())]};assert S0==rounds
 if mode=='solve':
  import seven19_twofold_sparse_dual as D
  H=D.high(24)-set(CUT.values());T=sorted({a for rr in D.signatures().values()for a in rr})
  # Reuse only self-contained exact source prices precomputed in the first layer. They are fully reverified by the replay.
  for dir in [z.parent/'six-small-br',z.parent/'seven-first-br']:
   for v in dir.glob(str(g)+'_*/cert'):
    o=json.loads(v.read_text());S=tuple(map(int,o['H']));assert o['g']==g and S in rounds;sf=certs/(key(S)+'.json')
    if not sf.is_file():shutil.copyfile(v,sf)
 bad=[];cnt={};sz=len(next(iter(rounds),()))
 for depth in range(sz,level+1):
  nx=set();cc=[0]*5
  for S in sorted(rounds):
   assert can(S)==S;k=key(S);f=certs/(k+'.json');w=reject(G,B+list(S));sf=p/k
   if w:cc[0]+=1;continue
   if mode=='solve'and not f.is_file()and not(sf/'open').is_file():
    if D.once(g,list(S),sf,H,T):assert (sf/'cert').is_file();shutil.copyfile(sf/'cert',f)
    else:(sf/'open').touch()
   if f.is_file():
    o=json.loads(f.read_text());assert o['g']==g and tuple(map(int,o['H']))==S
    if mode=='replay':check(f,z/'native'/k)
    cc[1]+=1;continue
   C=system(g,S,'grid')
   if mode=='replay':
    A=system(g,S,'arrangement');assert A==C,(C[:3],A[:3],set(C[3])^set(A[3]))
   if C and not C[0]:cc[0]+=1;continue
   if not C or depth==level:bad.append(S);cc[2]+=1;continue
   n,kmask,d,vs=C;cc[3]+=n;nx.update(can(S+(v,))for v in vs)
  cc[4]=len(nx);cnt[depth]=cc;print('ADAPTIVE',mode,g,depth,'N',len(rounds),'direct,price,open,raw_next,orbit_next',cc,flush=True);rounds=nx
  if not rounds:break
 print('ORIGINAL all-contraction first-source tree',g,'OPEN',len(bad),'complete?',not bad,flush=True)
 if mode=='replay':assert not bad
 else:(z/'status').write_text(json.dumps(dict(g=g,bad=[list(map(str,s))for s in bad],counts=cnt)))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-83b1d952473e"></a>

### astra_max_plane/seven19_allfold_features.py

~~~~~~py
"""Full-family actual-cut capacities under folds, computed by literal intersection counts, compressed by addition over graph-stabilizer orbits. An integer upwards round of per-column scores can only weaken necessity."""
from seven19_partition_constraints import allfold
from itertools import combinations
import os
import numpy as np
class FoldFeatures:
 def __init__(self,G,aut):
  E=list(combinations(range(8),2));gg=sum(1<<E.index(e)for e in G);ts={k:(h>>1,b)for h,k,_,b in allfold()if b>=3};rem=set(ts);masks=[];ends=[];rhs=[];cs=[];sz=[];df=[];div=[]
  maps=[[1<<E.index(tuple(sorted((p[i],p[j])))) for i,j in E]for p in aut]
  Pair={}
  if os.environ.get('SEVEN_EXACT_PAIR_CUT'):
   from seven19_pair_template_graphs import get
   Pair=get(gg)
  D={3:(1,21,11),4:(3,50,13),5:(3,55,15),6:(3,57,17),7:(7,133,18)}
  while rem:
   x=min(rem);I=[i for i in range(28)if x>>i&1];z=sorted({sum(p[i] for i in I)for p in maps});rem.difference_update(z);b=ts[x][1];f=(x&gg).bit_count();a,k,L=D[b];rr=k-a*(19-f)-(len(G)-f);rz=L-(19-f);scale=max(1,(a*len(z)+115)//116)
   if b==6 and f==2 and os.environ.get('SEVEN_NO_SIXCUT_LIFT'):
    rr+=1 # Exactly 17 sheets left, all real; 6 actual cuts cannot lift back to 18/7 in 6D.
   elif b==6 and f==2 and os.environ.get('SEVEN_EXACT_PAIR_CUT'):
    from seven19_pair_template_graphs import get
    dirs=tuple(e for e in G if x>>E.index(e)&1);assert len(dirs)==2
    if not Pair[dirs][-1]:rr+=1
   # Upper-round every individual score before adding; no equality assumptions on separate sheets.
   key=lambda t:(t+scale-1)//scale
   rhs +=[key(len(z)*rr),key(len(z)*rz)];div.append(scale);sz.append(len(z));cs.append(a);ends.append(len(masks));df.append(1<<(b-2));masks.extend([ts[j][0]for j in z]);
  self.mask=np.array([(h%(1<<64),h>>64) for h in masks],dtype=np.uint64);self.ends=np.array(ends);self.multi=np.array(cs);self.rhs=np.array(rhs,dtype=np.int32);self.df=np.repeat(df,sz).astype(np.int8);self.div=np.array(div)
 def features(self,inc):
  b=np.packbits(np.c_[inc,np.zeros(len(inc),dtype='int8')],axis=1,bitorder='little').copy().view('<u8').ravel().reshape(-1,2);Z=[]
  for i in range(0,len(inc),20):
   H=np.bitwise_count(b[i:i+20,:1]&self.mask[:,0])+np.bitwise_count(b[i:i+20,1:]&self.mask[:,1]);neg=np.add.reduceat(H==0,self.ends,axis=1,dtype=np.int16);pos=np.add.reduceat(H==self.df,self.ends,axis=1,dtype=np.int16);v=pos-self.multi*neg;W=np.stack([-(np.floor_divide(-v,self.div)),-(np.floor_divide(neg,self.div))],axis=2).reshape(len(H),-1);assert W.min()>=-127 and W.max()<=127;Z.append(W)
  return np.vstack(Z)if Z else np.empty((0,len(self.rhs)),dtype=np.int16)

~~~~~~


<a id="item-68ff9cee8cfa"></a>

### astra_max_plane/seven19_arm311_complete_replay.py

~~~~~~py
"""Standalone finite replay for the 3/1/1-arm graph, seven dimensions, nineteen real hyperplanes, multiplicity seven. No LP. Default recomputes the aggregate base of 1490 candidate normal orbits. Optional second argument: pre-verified Cramer aggregated-normal input. Optional third: existing original raw 8,793,608-row 7D catalogue for this graph. Peak scratch has one big native file; independent unpruned 260M exact set count may take several minutes."""
from pathlib import Path
import os,sys,subprocess,numpy as np
from seven19_response_rank_input import go as make
from seven19_eight_native import setup
from seven19_trigger_breakpoints import test as source_check
P=Path(__file__).resolve().parent;C=P/'certificate_examples';G=186679296
def run(path,base=None,reuse=None):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 def cm(args,out=None):
  u=subprocess.run([str(a)for a in args],cwd=z,env=env,stdout=subprocess.PIPE,text=True,check=True).stdout;print(u,end='',flush=True)
  if out:(z/out).write_text(u)
  return u
 def cc(n,s):
  j=z/n;cm(['c++','-O2','-std=c++17',P/s,'-o',j]);return j
 if base is None:
  from seven19_five_graph_replay import run as orig
  from seven19_triple_loss_input import run as nor
  orig(z,[]);base=z/'normals';nor('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if reuse is None:
  setup(z,G,base);atlas=z/'native.raw';cm([cc('origin','seven19_eight_native.cpp'),z/f'{G}.native-in',atlas])
 else:atlas=Path(reuse).resolve()
 cnt=cc('inventory','seven19_response_rank.cpp');lc=cc('true4D','seven19_response_local.cpp');ac=cc('true4D-independent','seven19_response_local_independent.cpp');ver=cc('true7D','seven19_response_price_verify.cpp')
 for K,total,orbs,n3,n4 in [(8,480,120,16,0),(9,793848,200172,1677,22),(10,260164824,65158623,117,0)]:
  d=z/f'L{K}';L=14-K;make(d,G,L);source_check(G,d/'input');o=cm([cnt,d]+(['minimal']if K==10 else[]));assert f'labelled {total} group reps {orbs} pass all 1701 sections {n3}'in o
  cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,L,'x']);o=cm([ac,d,L,'x']);assert f'local contradictions {n3-n4} passed onwards {n4}'in o
  if K==9:
   o=cm([ver,d/'input',atlas,C/'seven19_arm311_nine22.txt',d,'x',L]);assert '22 / 22 raw 8793608 min strict positive gap 799'in o
 f=z/'after-249';o=cm([ver,z/'L9/input',atlas,C/'seven19_arm311_all249.txt',f]);assert 'open canonical 337 of 1007 labelled 1114 min strict integer gap 30'in o
 assert f.read_bytes()==(C/'seven19_arm311_integer_survivors337.tsv').read_bytes();q=np.loadtxt(f,dtype='i4');assert [int(np.sum(14-q[:,1]==s))for s in(8,9,10)]==[11,115,211]and np.max(14-q[:,1])==10
 print('PASS whole seven-dimensional three-arm (3,1,1) cut graph is impossible, including ordinary, unsaturated and all weight families; f(7,7) still undecided.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-6922d57495d3"></a>

### astra_max_plane/seven19_backbone_input_cold.py

~~~~~~py
"""Independently generate all elementary objects of the P6/Y221 nine-row proof. Uses ONLY the 127-bit actual source incidence/proved row atlas, finite four-cube cut-graph catalogue, direct low-dimensional linear algebra. No LP, no saved energy/feature matrices or relaxed witnesses."""
from seven19_backbone_local import parts,base5
from four15_real_templates import C,E
from pathlib import Path
from itertools import permutations,combinations
import numpy as np,sys
DTP=[('mask','<u8',2),('base','<u2'),('flag','<u2')]
def prepare(ty,atlas,cat,out,cap):
 t=Path(out);t.mkdir(exist_ok=True,parents=True);A=np.memmap(atlas,dtype=DTP,mode='r');P=np.arange(1,128,dtype=np.int32);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=7-sum((P>>u^P>>v)&1 for u,v in G);e7=list(combinations(range(7),2));L=[];F0=[];I=np.flatnonzero(A['flag']&7);Z=A[I];raw=[int(a)+(int(b)<<64)for a,b in Z['mask']];coords=np.arange(1,128,dtype=np.int32);X=np.unpackbits(Z['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];bases=[];fold3=[((s&8)<<3)+sum(3<<(2*k)for k in range(3)if s>>k&1)for s in range(16)]
 for m in raw:bases.append(C.index(sum(1<<s for s,r in enumerate(fold3)if m>>r&1)))
 for n,(a,b)in enumerate(G[:3]):
  mask=sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1==0);parts6=[(i,)for i in range(8)if i not in(a,b)]+[(a,b)];loc={i:j for j,bl in enumerate(parts6)for i in bl};fixed={tuple(sorted((loc[u],loc[v])))for k,(u,v)in enumerate(G)if k!=n};C6={mask&sum(1<<s for s in range(1,128)if(s>>parts6[u][0]^s>>parts6[v][0])&1):ed for ed in e7 for u,v in [ed]};rows=[j for j,m in enumerate(raw)if m&mask in C6];ed={j:C6[raw[j]&mask]for j in rows};res=[]
  for i,j,k in combinations(rows,3):
   gr=fixed|{ed[i],ed[j],ed[k]};
   if len(gr)==7 and not any(all(d in gr for d in combinations(g,2))for g in combinations(range(7),3)):res.append((i,j,k))
  L.append(res)
 with (t/'local.dat').open('wb')as h:
  def save0(x,d):np.asarray(x,dtype=d).tofile(h)
  save0(list(map(len,L)),'<i4');save0(D,'i1');
  for R in L:
   save0(X[np.array(R)].sum(axis=1),'i1');save0([sum(1<<(4*bases[i])for i in z)for z in R],'<u8')
  old=(1<<(4*E.index((0,1))))+(1<<(4*E.index((1,2))));save0([old],'<u8');Q=set();cy=[[E.index(tuple(sorted((p[i],p[j]))))for i,j in E]for p in permutations(range(5))]
  for l in Path(cat).read_text().splitlines():
   n,g,_,ok=map(int,l.split()[:4]);
   if not ok or not 11<=n<=cap:continue
   row=[g>>(2*i)&3 for i in range(10)]
   for perm in cy:
    val=sum(x<<(4*i)for x,i in zip(row,perm));candidates={val}
    for _ in range(n-11):candidates={v-(1<<(4*j))for v in candidates for j in range(10)if (v>>(4*j))&15}
    Q|=candidates
  save0([len(Q)],'<i4');save0(sorted(Q),'<u8');sl=[[min((x:=sum(q[i]for i in range(3)if z>>i&1)),255^x)-1 for z in range(1,8)]for q in parts(4)];assert len(sl)==1701;save0(sl,'u1')
 n,p=base5(t/'small3.bin');print('COLD independent 9-row true source group options',list(map(len,L)),'allowed fourD cut multigraphs',len(Q),'genuine 3D five-sheet envelopes',n,p,flush=True)
if __name__=='__main__':prepare(*sys.argv[1:5],int(sys.argv[5]))

~~~~~~


<a id="item-edaa7d44cdb3"></a>

### astra_max_plane/seven19_backbone_intersect.py

~~~~~~py
"""Intersect real 3D section-feasible anchored nine-row backbones with the best stored exact full-incidence capacities (never infer NO from a missing price). Every cached extremal payoff is an exploratory optimization; the cold C++ checker independently repeats those used in the final cover."""
from pathlib import Path
import numpy as np,sys,json,hashlib
from seven19_matching_hull import init

def run(ty,dr):
 r=Path(dr);t=r/f'{ty}-triple-leaf';cache=r/f'{ty}-back-native-support';pack=t/'triples.npz'
 if not pack.exists():
  d,w,*_=init(ty,dr,-3,1);np.savez_compressed(pack,d=d,a=w[0],b=w[1],c=w[2]);del w,_
 P=np.load(pack);D=P['d'];W=[P[q].astype(np.int32)for q in 'abc'];C=sorted(int(f.stem[5:])for f in t.glob('local*.i32'));A=[np.fromfile(t/f'local{j}.i32',dtype=np.int32)for j in C];b=len(W[2]);allz=np.concatenate(A);aaa=allz//b;ccc=allz%b;jjj=np.concatenate([np.repeat(j,len(a))for a,j in zip(A,C)]);X=W[0][aaa]+W[1][jjj]+W[2][ccc];cid=np.empty((len(X),0));cost=[];yy=[];z=[];T=[];inputs=[];qq=set()
 for d in ['back-g1-m-3','back2-g1-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1','triple-leaf']:
  for f in (r/f'{ty}-{d}').glob('y*.json'):
   y=np.array(json.loads(f.read_text()),dtype='i');key=hashlib.sha256(y.astype('<i4').tobytes()).hexdigest();p=cache/key
   if key in qq or not p.exists():continue
   qq.add(key);paid=json.loads(p.read_text());tar=int(y@D)-4*paid[0][0]-max(v for v,i in paid);yy.append(y);z.append(tar);inputs.append((d,f.name));
 ids=np.arange(len(X));s0=len(ids);used=[]
 # calculate only the still-open raw backbones; cap integer width guaranteed by weights summed to about two million in the discovery LP.
 for j,(y,tar)in enumerate(zip(yy,z)):
  val=X[ids]@y;ok=val>=tar
  if not all(ok):used.append((inputs[j],int((~ok).sum())));ids=ids[ok]
  if not len(ids):break
 for j in C:
  z0=allz[ids[jjj[ids]==j]];z0.tofile(t/f'priceandlocal{j}.i32');print('local5 + exact full point price',j,len(z0),'of',len(A[C.index(j)]),flush=True)
 print('real integer candidate tails',len(ids),'from',s0,'cached prices',len(yy),'used',len(used),flush=True);(t/'usedlocal.json').write_text(json.dumps(used));
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-223e3ab4e1c3"></a>

### astra_max_plane/seven19_backbone_leaf.py

~~~~~~py
"""Customized exact endpoint for each still locally allowed 9-row backbone. The remaining 5 true physical rows are 4 noncuts in the 4D quotient + one arbitrary, with no assumption that they have the same frequencies as other backbones."""
from seven19_matching_hull import init
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import numpy as np,sys,json,os,hashlib
def run(ty,dr,pre='local4raw_'):
 r=Path(dr);t=r/f'{ty}-triple-leaf';g=1 if ty=='P'else 2;D,W,cs,cent,ct,ora,ft,cf=init(ty,dr,-3,g);A,I,SR,G,LX=cf;src=sorted(t.glob(pre+'*.i32'));cases=[(int(f.stem[len(pre):]),int(h)//len(W[2]),int(h)%len(W[2]))for f in src for h in np.fromfile(f,dtype='<i4')];T=np.array([D-W[0][a]-W[1][j]-W[2][b]for j,a,b in cases],dtype='i');
 if not cases:print("no native leaves to check",flush=True);return
 openq=set(range(len(cases)));ds=[set(),set()];yy=sorted(t.glob('y*.json'));ys=[];frac=[]
 def val(y):
  b,s=ora(y)
  for i,j in enumerate(s):ds[i].add(j)
  return T@y-(5-g)*b[0]-g*b[1]
 val(np.zeros(len(D),dtype='i'))
 for f in yy:
  w=np.array(json.loads(f.read_text()),dtype='i');cp=val(w);openq-=set(np.flatnonzero(cp>0));ys.append(w)
 added=0;cache=r/f'{ty}-back-native-support'
 for source in [f'back-g{g}-m-3',f'back2-g{g}-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1']:
  for f in (r/f'{ty}-{source}').glob('y*.json'):
   y=np.array(json.loads(f.read_text()),dtype='i');p=cache/hashlib.sha256(y.astype('<i4').tobytes()).hexdigest()
   if not p.exists():continue
   rec=json.loads(p.read_text());ds[0].add(rec[0][1]);ds[1].add(max(rec)[1]);margin=T@y-(5-g)*rec[0][0]-g*max(a for a,k in rec);nq=set(np.flatnonzero(margin>0))&openq
   if nq:(t/f'y{len(ys):05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(y);openq-=nq;added+=len(nq)
 print('actual native five-sheet tails',len(cases),'pending',len(openq),'other previously priced',added,flush=True)
 for i,c in enumerate(cases):
  if i not in openq:continue
  for it in range(200):
   ids=[np.array(sorted(z),dtype=int)for z in ds];X=np.concatenate([ft(s)for s in ids]);n=len(X);eq=np.zeros((2,n+1));eq[0,:len(ids[0])]=1;eq[1,len(ids[0]):n]=1
   v=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(np.c_[-X.T,-np.ones(len(D))]),b_ub=-T[i],A_eq=csc_matrix(eq),b_eq=[5-g,g],bounds=(0,None),method='highs');assert v.success
   if v.fun<1e-8:frac.append(c);print('actual fractional endpoint',c,it,flush=True);break
   y=np.rint(-v.ineqlin.marginals*2e6).clip(0,None).astype('i');cp=val(y);nz=set(np.flatnonzero(cp>0))&openq
   if nz:(t/f'y{len(ys):05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(y);openq-=nz;print('original-price NO',c,it,'new',len(nz),'open',len(openq),'min margin',int(cp[list(nz)].min()),flush=True)
   if i not in openq:break
 print('raw local candidates',len(cases),'certified exact native capacity NO',len(cases)-len(openq),'still open',[cases[i]for i in sorted(openq)],flush=True);(t/(pre+'unresolved.json')).write_text(json.dumps([cases[i]for i in sorted(openq)]))
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-65c3ab88bf16"></a>

### astra_max_plane/seven19_backbone_local.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,7>;template<typename A>void read0(ifstream&f,A* a,int n){f.read((char*)a,sizeof(A)*n);assert(f);}int main(int ac,char**av){assert(ac>=3);string root=av[1];ifstream f(root+"/local.dat",ios::binary),cube(root+"/small3.bin",ios::binary);int N[3];read0(f,N,3);T D{};read0(f,&D,1);vector<T>H[3];vector<K>G[3];for(int l=0;l<3;l++){H[l].resize(N[l]);G[l].resize(N[l]);read0(f,H[l].data(),N[l]);read0(f,G[l].data(),N[l]);}K old;read0(f,&old,1);int n;read0(f,&n,1);vector<K>allowed(n);read0(f,allowed.data(),n);set<K> can(allowed.begin(),allowed.end());array<S,1701>slices{};read0(f,slices.data(),1701);vector<unsigned char>OK(279936);read0(cube,OK.data(),279936);
 for(int g=2;g<ac;g++){int c=atoi(av[g]);ifstream q(root+"/live"+to_string(c)+".npy",ios::binary);bool full=bool(q);vector<int>ls;if(full){char m[10];q.read(m,10);int ln=(unsigned char)m[8]+256*(unsigned char)m[9];q.seekg(ln,ios::cur);int s;while(q.read((char*)&s,4))ls.push_back(s);}else{for(int i=0;i<N[0]*N[2];i++)ls.push_back(i);}ofstream out(root+"/local"+to_string(c)+".i32",ios::binary);int gr=0,points=0,local=0;vector<S>sl(slices.begin(),slices.end());array<int,1701>fails{};int visits=0;
 for(int h:ls){int a=h/N[2],b=h%N[2];if(!can.count(old+G[0][a]+G[1][c]+G[2][b]))continue;gr++;array<int,127>need{};bool bad=0;for(int i=0;i<127;i++){need[i]=max(0,D[i]-H[0][a][i]-H[1][c][i]-H[2][b][i]);if(need[i]>5){bad=1;break;}}if(bad)continue;points++;for(int j=0;j<1701;j++){int v=0;for(int k=6;k>=0;k--)v=6*v+need[sl[j][k]];if(!OK[v]){bad=1;fails[j]++;if(j>=8)swap(sl[j],sl[j/2]);break;}}if(bad)continue;out.write((char*)&h,4);local++;}
 cout<<"conditional actual 9/14 designated original rows: center "<<c<<" counted "<<ls.size()<<" fourD cut-graph eligible "<<gr<<" individual point "<<points<<" all 1701 actual three-dimensional sections of remaining five "<<local<<endl;}}

~~~~~~


<a id="item-ef5593c7a8a8"></a>

### astra_max_plane/seven19_backbone_local.py

~~~~~~py
"""Fold every eight-label residual down to 3D (all 1701 partitions). The exact down-set of 5 arbitrary real nonorigin sheets on the 7 Boolean points is only 6^7 bytes. Also require that the 11 already fixed 4D true roles extend to an actually realizable 11/12-true-cut 16/7 cut multigraph. These are integer necessary tests, never sufficient."""
from seven19_matching_hull import init
from four15_real_templates import C,E
from fractions import Fraction
from pathlib import Path
from itertools import combinations,permutations
import numpy as np,sys,json,subprocess
P=Path(__file__).resolve().parent
def faces():
 V=[[s>>j&1 for j in range(3)]for s in range(1,8)];F=set()
 for z in combinations(V,3):
  M=[list(map(Fraction,row+[1]))for row in z];go=True
  for i in range(3):
   n=next((u for u in range(i,3)if M[u][i]),-1)
   if n<0:go=False;break
   M[i],M[n]=M[n],M[i];a=M[i][i];M[i]=[x/a for x in M[i]]
   for u in range(3):
    if u!=i:
     a=M[u][i];M[u]=[x-a*y for x,y in zip(M[u],M[i])]
  if go:
   f=sum(1<<i for i,r in enumerate(V)if sum(x*j[-1]for x,j in zip(r,M))==1);F.add(f)
 F=[s for s in F if not any(s!=t and (s&t)==s for t in F)];return sorted(F)
def base5(out):
 F=faces();coeff=[sum(6**j for j in range(7)if m>>j&1)for m in F];S={0}
 for _ in range(5):S={s+c for s in S for c in coeff}
 u=np.zeros(6**7,dtype=np.uint8);u[list(S)]=1;mat=u.reshape((6,)*7)
 for i in range(7):
  ax=mat.swapaxes(i,0)
  for d in range(4,-1,-1):ax[d]|=ax[d+1]
 u.tofile(out);return len(F),int(u.sum())
def parts(k):
 z=[1];L=[]
 def r(i):
  if i==8:
   if len(z)==k:L.append(z.copy())
   return
  for j in range(len(z)):
   z[j]|=1<<i;r(i+1);z[j]^=1<<i
  if len(z)<k:z.append(1<<i);r(i+1);z.pop()
 r(1);return L
def go(ty,dr):
 r=Path(dr);D,W,c,cent,cnt,o,ft,cf=init(ty,dr,-3,1);A,I,ST,GA,LX=cf;t=r/f'{ty}-triple-leaf';t.mkdir(exist_ok=True);f=t/'local.dat';out=f.open('wb');write=lambda ar,k:np.asarray(ar,dtype=k).tofile(out);sizes=[len(z)for z in W];write(sizes,'<i4');write(D[:127],np.int8)
 for z,sig in zip(W,c):
  write(z[:,:127],np.int8);hs=[]
  for sub in sig:hs.append(sum(1<<(4*C.index(int(h)))for h in ST['base'][list(sub)]))
  write(hs,'<u8')
 fixed=(1<<(4*E.index((0,1))))+(1<<(4*E.index((1,2))));write([fixed],'<u8');Q=set();cy=[]
 for perm in permutations(range(5)):cy.append([E.index(tuple(sorted((perm[i],perm[j]))))for i,j in E]);
 cap=12 if ty=='P'else 13
 for l in (r.parent/'fourhi'/'catalog').read_text().splitlines():
  z=list(map(int,l.split()));n,g,_,yes=z[:4]
  if not yes or n<11 or n>cap:continue
  row=[g>>(2*i)&3 for i in range(10)]
  for p in cy:
   u=sum(v<<(4*i)for i,v in zip(p,row));possible={u}
   for _ in range(n-11):possible={v-(1<<(4*j))for v in possible for j in range(10)if (v>>(4*j))&15}
   Q|=possible
 write([len(Q)],'<i4');write(sorted(Q),'<u8');spl=[]
 for q in parts(4):spl.append([min((s:=sum(q[i]for i in range(3)if m>>i&1)),255^s)-1 for m in range(1,8)])
 assert len(spl)==1701;write(spl,np.uint8);out.close();ys,cl=base5(t/'small3.bin');print('native triples',sizes,'row-price graph costs allowed',len(Q),'slices',len(spl),'3D maximal traces',ys,'5-row bounds profiles',cl,flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-08849d6d43e0"></a>

### astra_max_plane/seven19_backbone_pipeline.py

~~~~~~py
"""Process projected triple branches as soon as the broad first-stage geometric solver has confirmed they really need a refinement. Reconcile against terminal 'left' at the end. Saves no duplicate large native tables."""
from pathlib import Path
import subprocess,os,sys,json,re,time
P=Path(__file__).resolve().parent
def run(ty,dr,g):
 r=Path(dr);d=r/f'{ty}-triple-leaf';p=r/f'{ty}-back-g{g}-m-3';fn=r/f'{ty}back{g}all.log';done=set();mark=d/'stream-done';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');done=set(json.loads(mark.read_text()))if mark.exists()else set()
 for n,src in [('stream-local3','seven19_backbone_local.cpp'),('stream-local4','seven19_fourfold_local.cpp')]:
  ex=r/n;ss=P/src
  if not ex.exists()or ex.stat().st_mtime<ss.stat().st_mtime:subprocess.run(['c++','-std=c++17','-O3',ss,'-o',ex],check=True)
 while True:
  f=fn.read_text()if fn.exists()else'';C={int(x)for x in re.findall(r'relaxed center (\d+) iterations',f)};last=None
  if 'summary 'in f and(p/'left').exists():last=set(json.loads((p/'left').read_text()));C|=last
  for j in sorted(C-done):
   for cmd in [[r/'stream-local3',d,j],[r/'stream-local4',d,'local',j]]:subprocess.run(list(map(str,cmd)),env=env,check=True)
   done.add(j);mark.write_text(json.dumps(sorted(done)));print('completed necessary true local 3D and 4D',j,flush=True)
  if last is not None and last<=done:print('all final central representatives covered',sorted(last),flush=True);break
  time.sleep(2)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))

~~~~~~


<a id="item-41cb063cf4b4"></a>

### astra_max_plane/seven19_backbone_sieve.py

~~~~~~py
"""Final integral designation of all nine matching-generated original rows. Relaxes only the five remaining rows; any nonnegative integer price now subtracts actual contributions of three exact physical triples instead of their independent suprema."""
from seven19_matching_hull import init
from pathlib import Path
import numpy as np,sys,json,time,hashlib,itertools

def run(ty,dr,cc='-',du='2',extra='0'):
 r=Path(dr);g,mode=1,-3;D,W,cs,cent,cnt,ora,ft,cf=init(ty,dr,mode,g);N=len(D);C=json.loads((r/f'{ty}-back-g1-m-3'/'left').read_text())if cc=='-'else list(map(int,cc.split(',')));C=sorted(set(C)&set(cent));Y={};direct=r/f'{ty}-triple-leaf';direct.mkdir(exist_ok=True)
 for d in ['back-g1-m-3','back2-g1-m-3','back-g0-m-1','back-g1-m-1','back-g1-m0','back-g1-m1','triple-leaf']:
  for f in sorted((r/f'{ty}-{d}').glob('y*.json')):
   w=np.array(json.loads(f.read_text()),dtype='i');Y[w.tobytes()]=w
 if int(extra):
  for f in sorted((r/f'{ty}-T13-prices').glob('y*.json'))[::int(extra)]:
   y=np.zeros(N,dtype='i');y[:142]=json.loads(f.read_text());Y[y.tobytes()]=y
 # All singleton exact constraints (for these, use an upper1 for every remaining row, even if the genuine class cannot hit a particular requested trigger). This is distinct from assuming real attainment.
 V=[]
 for i in range(142):
  y=np.zeros(N,dtype='i');y[i]=1;V.append((int(D[i]-5),[w[:,i].astype(np.int32)for w in W]));
 for ii,y in enumerate(Y.values()):
  b,s=ora(y);z=int(y@D)-sum(v*q for v,q in zip(b,cnt));sl=[np.asarray(w@y,dtype=np.int32)for w in W];V.append((z,sl))
  if (ii+1)%100==0:print('support',ii+1,'of',len(Y),flush=True)
 def score(p):
  z,(a,c,b)=p;return (z-c[C].mean()-a.mean()-b.mean())/(1.+a.std()+b.std()+c[C].std())
 V.sort(key=score,reverse=True);print('price size',len(V),'all centers',C,flush=True);st={};tot=0;bcount=len(W[2]);goal=int(du)
 for j in C:
  ok=np.ones((len(W[0]),len(W[2])),dtype=bool);I=J=None
  for z,(a,c,b)in V:
   need=z-c[j];
   if I is None:
    ok&=a[:,None]+b[None,:]>=need;nn=ok.sum()
    if nn<50000:I,J=np.where(ok)
   else:
    ac=a[I]+b[J]>=need;I=I[ac];J=J[ac]
   if I is not None and len(I)==0:break
  if I is None:I,J=np.where(ok)
  st[j]=len(I);tot+=len(I)
  if len(I)<=max(200000,goal):np.save(direct/f'live{j}.npy',(I.astype(np.int32)*bcount+J.astype(np.int32)))
  print('exact full triple pruning',j,len(I),'of',len(W[0])*len(W[2]),'active group0 anchors',np.unique(I).size,flush=True)
 (direct/'preliminary.json').write_text(json.dumps(st));print('remaining',tot,'in',len(C),'centers',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-a38ace1e7c30"></a>

### astra_max_plane/seven19_base_split.cpp

~~~~~~cpp
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;int mat[18][7],ns=18;vector<vector<U>>hits;long long nodes;int go(array<unsigned,18>v){nodes++;for(;;){int yes[64]{},can[64]{};bool fixed=true;for(int i=0;i<ns;i++){U a=0,b=~0ull;for(auto w=v[i];w;w&=w-1){U j=hits[i][__builtin_ctz(w)];a|=j;b&=j;}for(U w=a;w;w&=w-1)can[__builtin_ctzll(w)]++;for(U w=b;w;w&=w-1)yes[__builtin_ctzll(w)]++;fixed&=!(v[i]&(v[i]-1));}
bool ch=false;int sx=-1,score=-200000;for(int s=0;s<64;s++){if(can[s]<6)return 0;if(yes[s]>=6)continue;if(can[s]==6){for(int i=0;i<ns;i++)if(v[i]&(v[i]-1)){for(auto w=v[i];w;w&=w-1)if(hits[i][__builtin_ctz(w)]>>s&1){v[i]=w&-w;ch=true;break;}}if(ch)break;}int t=-100*(can[s]-6)+yes[s];if(t>score){score=t;sx=s;}}
if(ch)continue;if(sx<0)return 1;assert(!fixed);int ii=-1,jj=-1,bb=-1;for(int i=0;i<ns;i++)if(v[i]&(v[i]-1))for(auto w=v[i];w;w&=w-1){int j=__builtin_ctz(w);if(hits[i][j]>>sx&1){int h=__builtin_popcountll(hits[i][j]);if(h>bb){bb=h;ii=i;jj=j;}}}assert(ii>=0);auto z=v;z[ii]=1u<<jj;if(go(z))return 1;v[ii]^=1u<<jj;return go(v);}}
int main(){for(auto&r:mat)for(int&j:r)cin>>j;for(int a=0;a<7;a++){hits.clear();nodes=0;array<unsigned,18>v{};for(int i=0;i<18;i++){int z[64]{},b[6],t=0;for(int j=0;j<7;j++)if(j!=a)b[t++]=mat[i][j];map<int,U>h;for(int s=0;s<64;s++){z[s]=s?z[s&(s-1)]+b[__builtin_ctz((unsigned)s)]:0;h[1-z[s]]|=1ull<<s;}vector<U>L;for(auto[p,k]:h)L.push_back(k);hits.push_back(L);v[i]=(1u<<L.size())-1;}int res=go(v);cout<<a<<' '<<res<<' '<<nodes<<endl;}}

~~~~~~


<a id="item-8a5c8eb8ee7f"></a>

### astra_max_plane/seven19_base_split_verify.py

~~~~~~py
"""Exact native audit of the known isolated six-dimensional 18-by-7 optimum and all of its seven possible affine split lifts."""
import json,tempfile,subprocess
from pathlib import Path
from verify_seven17_nocut import standard_rank
P=Path(__file__).parent.resolve();L=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];X=[tuple((i>>j)&1 for j in range(6))for i in range(1,64)];A=[[sum(c*d for c,d in zip(l['a'],x))==l['b']for l in L]for x in X];assert min(map(sum,A))==7 and len(L)==18
for i in range(18):assert standard_rank([x for x,h in zip(X,A)if h[i]and sum(h)==7])==6
assert all(l['b']==1 for l in L);Y='\n'.join(' '.join(map(str,l['a']+[2-sum(l['a'])]))for l in L)
with tempfile.TemporaryDirectory()as t:
 e=Path(t)/'search';subprocess.run(['c++','-O3','-std=c++17',str(P/'seven19_base_split.cpp'),'-o',e],check=True);out=subprocess.check_output([e],input=Y,text=True);print(out,end='');Z=[list(map(int,s.split()))for s in out.splitlines()];assert [l[:2]for l in Z]==[[i,0]for i in range(7)]
print('PASS: any seven-cube 19-by-7 cover contracts at every true cut to a six-cube optimum not dominated by the known 18-row example')

~~~~~~


<a id="item-cb180c55e117"></a>

### astra_max_plane/seven19_bulk_orbit_prices.py

~~~~~~py
"""A single labelled quotient-direction price simultaneously excludes many different Fourier-signature multiplicities. Only integer dot products, no solver status trusted. Also creates memory-mapped integer option atlas."""
from pathlib import Path
import numpy as np,json,sys,os
from collections import Counter
def pack(f):
 f=Path(f);meta=f.with_suffix('.packed');bin0=f.with_suffix('.i8')
 if meta.exists()and bin0.exists():return meta
 text=f.read_text();key='"options":';pos=text.index(key);beg=pos+len(key);assert text[beg]=='{';i=beg+1;dec=json.JSONDecoder();offs={};t=0;temp=bin0.with_suffix('.partial-i8')
 with temp.open('wb')as out:
  while text[i]!='}':
   h,i=dec.raw_decode(text,i);assert text[i]==':';rows,i=dec.raw_decode(text,i+1);a=np.array(rows,dtype='int16');assert not len(a)or (a.min()>=-127 and a.max()<=127);offs[h]=[t,t+len(a)];t+=len(a);a.astype('int8').tofile(out)
   if text[i]==',':i+=1
   else:assert text[i]=='}';break
 os.replace(temp,bin0);J=json.loads(text[:beg]+'{}'+text[i+1:]);del J['options'];J['offs']=offs;meta.write_text(json.dumps(J,separators=(',',':')));return meta
def get(f):
 meta=pack(f);J=json.loads(meta.read_text());d=len(J['target']);b=np.memmap(meta.with_suffix('.i8'),mode='r',dtype='i1').reshape(-1,d);O=J.pop('offs');J['options']={i:b[l:r]for i,(l,r)in O.items()};return J
_price_cache={}
def scan_exact(B,v):
 if not len(B):return -10000000000
 nz=np.flatnonzero(v)
 if not len(nz):return 0
 if len(nz)<=6:
  u=np.zeros(len(B),dtype=np.int64)
  for i in nz:u+=B[:,i].astype(np.int64)*v[i]
  return int(u.max())
 return max(int((B[q:q+2048]@v).max())for q in range(0,len(B),2048))
def bulk(fname,dr,lim):
 J=get(fname);O=J['options'];dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);P=len(J['layers']);d=len(J['target']);D0=np.array(J['target']);row=J['profiles'];M=len(row);Ix=max(map(int,O))+1;depth=max(len(L)for e,L in row);qi=np.zeros((M,depth),dtype='int16');qn=np.zeros_like(qi);D=np.zeros((M,len(D0)+P),dtype='int64')
 for k,(e,L)in enumerate(row):
  for j,(i,v) in enumerate(L):qi[k,j]=i;qn[k,j]=v
  D[k]=np.r_[D0,-D0[:P]-np.array(e)[J['layers']]]
 Y=Counter();todo=set(range(M))
 def pars(tr):
  if tr[0]=='p':Y[tuple(tuple(v)for v in tr[1])]+=1
  if tr[0]=='s':pars(tr[3]);pars(tr[4])
 for f in sorted(dr.glob('case*.json')):
  z=json.loads(f.read_text());i=int(f.stem[4:]); 
  if z['st']=='NO':todo.remove(i);pars(z['tree'])
  elif z['st']=='yes':todo.remove(i)
 st=len(todo);zy=0
 key0=str(Path(fname).resolve());c0=_price_cache.setdefault(key0,{})
 if len(c0)>640:c0.clear()
 for ss,freq in Y.most_common(lim):
  if not todo:break
  y=np.zeros(D.shape[1],dtype='int64')
  for j,v in ss:y[j]=v
  cs=y[:d].copy();cs[:P]-=y[d:];qt=c0.get(ss)
  if qt is None:qt=np.full(Ix,-(1<<59),dtype='int64');c0[ss]=qt
  active=np.unique(qi[list(todo)].reshape(-1));
  for i in active:
   if qt[i]==-(1<<59):qt[i]=scan_exact(O[str(i)],cs)if str(i)in O else 0
  assert sum(map(abs,map(int,y)))*max(200,int(np.abs(D).max()))*16<2**60
  rows=np.fromiter(todo,dtype=np.int32);dd=(qt[qi[rows]]*qn[rows]).sum(axis=1)-D[rows]@y;new=set(map(int,rows[dd<0]))
  for k in new:
   fd=dr/f'case{k:04d}.json';tmp=fd.with_suffix('.pricepart');tmp.write_text(json.dumps({'st':'NO','tree':['p',ss],'pooled':True},separators=(',',':')));os.replace(tmp,fd)
  todo-=new;zy+=bool(new)
 print(J['graph'],'pool',len(Y),'eligible',st,'remaining',len(todo),'effective prices',zy,flush=True);return todo
if __name__=='__main__':bulk(sys.argv[1],sys.argv[2],int(sys.argv[3]))

~~~~~~


<a id="item-3af72b4aad00"></a>

### astra_max_plane/seven19_bulk_pipeline.py

~~~~~~py
"""Seek more rigorous price certificates in unclosed signatures; heuristic YES in the orbit relaxation is NOT a geometric cover. Stops explicitly with open profiles when instructed."""
from pathlib import Path
import numpy as np,sys,json,os,time
from seven19_bulk_orbit_prices import get,bulk
from seven19_orbit_integer import solve
def run(f,od,batch,passes,sec):
 dr=Path(od);dr.mkdir(exist_ok=True,parents=True);J=get(f);M=len(J['profiles']);rng=np.random.default_rng(9177)
 for i in range(passes):
  rem=sorted(bulk(f,dr,160));print('pass',i,len(rem),flush=True)
  if not rem:return
  # Mix troublesome and new regions, excluding proved and relaxation-only YES. These YES branches stay unresolved for the source geometry.
  if len(rem)>batch:rem=rng.choice(rem,size=batch,replace=False)
  for k0 in rem:
   k=int(k0);z=solve(J,k,time.monotonic()+sec);fd=dr/f'case{k:04d}.json';tp=fd.with_suffix('.pending');tp.write_text(json.dumps(z,separators=(',',':')));os.replace(tp,fd)
  print('added clues',len(rem),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))

~~~~~~


<a id="item-d0aafb5c05ee"></a>

### astra_max_plane/seven19_bundle_controls.cpp

~~~~~~cpp
#define main proof_engine_main
#include "seven19_bundle_exact.cpp"
#undef main
#include <random>
int main(){
 std::mt19937 rr(20261129);L=2;useAffine=true;sec.assign(12,S{0,1,2,3,4,5,6});int pow=1;for(int i=0;i<7;i++)pw[i]=pow,pow*=3;local.assign(pow,1);int ok=0,bad=0;long long passed=0;
 for(int it=0;it<180;it++){ng=1+rr()%5;vector<int>sz(ng);R init{};for(int p=0;p<128;p++)init[p]=2;for(int e=0;e<ng;e++){order[e]=e;sz[e]=1+rr()%4;bb[e].b.assign(sz[e],B{});for(auto&b:bb[e].b){for(int p=0;p<7;p++)b.x[p]=rr()%3;}}for(int p=0;p<7;p++)init[p]=(rr()%2?ng:rr()%(2*ng+3));long long naive=0;auto recb=[&](auto&&self,int i,R s)->void{if(i==ng){naive+=Native2::allow(s);return;}for(auto&b:bb[i].b){R t=s;for(int j=0;j<127;j++)t[j]-=b.x[j];self(self,i+1,t);}};recb(recb,0,init);hits=0;CSP::start(init);assert(hits==naive);ok+=hits>0;bad+=!hits;passed+=hits;}
 cout<<"PASS exhaustive direct row choices exactly match strengthened integer bundle CSP on "<<ok<<" positive controls and "<<bad<<" negative controls, "<<passed<<" surviving physical two-plane completions' profiles.\n";
}

~~~~~~


<a id="item-5822e7ab6e24"></a>

### astra_max_plane/seven19_bundle_csp.hpp

~~~~~~hpp
// Whole source bundles are the variables. For each original point, forward propagation keeps a bundle option only when its cost + the conditional per-point minima of every other current domain fits. This is a standard relaxation of the simultaneous integer constraints; enumerate on the smallest actual surviving domain and repropagate. No graph symmetry is applied to the singles. Integrality and Boolean/affine geometry are checked at every surviving leaf.
namespace CSP{
using U64=uint64_t;struct Dom{vector<U64>a;int n;};using Ds=array<Dom,5>;struct Table{int nw=0;vector<U64>q;array<unsigned char,128> maximum{};U64*at(int p,int v){return q.data()+(p*3+v)*nw;}};array<Table,5>T;R initS;long long calls,checks;int tight;
void rec(Ds ds){
 ++calls;R mins[5]{},z;bool any=false;
 for(;;){z=initS;for(int i=0;i<ng;i++){auto &d=ds[i];auto&t=T[i];for(int p=0;p<127;p++){int mx=t.maximum[p],k=0;
   if(d.n==1){int w=0;while(!d.a[w])w++;int j=w*64+__builtin_ctzll(d.a[w]);k=bb[order[i]].b[j].x[p];}
   else for(;k<mx;k++){U64*ptr=t.at(p,k);int j=0;while(j<t.nw&&!(d.a[j]&ptr[j]))j++;if(j<t.nw)break;}mins[i][p]=k;z[p]-=k;if(z[p]<0)return;}}
  any=false;for(int i=0;i<ng;i++){auto&d=ds[i];if(d.n<=1)continue;auto&t=T[i];bool dirty=false;
   for(int p=0;p<127;p++){int k=z[p]+mins[i][p];if(k>=t.maximum[p])continue;U64*q=t.at(p,k);bool live=false;for(int j=0;j<t.nw;j++){U64 zz=d.a[j]&q[j];if(zz!=d.a[j])dirty=true;d.a[j]=zz;live|=zz!=0;}if(!live)return;}
   if(dirty){d.n=0;for(auto a:d.a)d.n+=__builtin_popcountll(a);if(!d.n)return;any=true;}
  }if(!any)break;
 }
 int at=-1;for(int i=0;i<ng;i++)if(ds[i].n>1&&(at<0||ds[i].n<ds[at].n))at=i;
 if(!optimistic(z,at<0?(useAffine?0:(int)sec.size()):12))return;
 if(useAffine&&!Native2::allow(z,at>=0))return;
 if(at<0){hits++;return;}auto orig=ds[at];for(int w=0;w<orig.a.size();w++)for(U64 b=orig.a[w];b;b&=b-1){Ds kids=ds;auto&d=kids[at];fill(d.a.begin(),d.a.end(),0);d.a[w]=b&-b;d.n=1;rec(std::move(kids));}
}
void start(R s){
 Ds d;initS=s;for(int i=0;i<ng;i++){int e=order[i],n=bb[e].b.size(),words=(n+63)/64;auto&t=T[i];t.nw=words;t.q.assign(127*3*words,0);d[i].a.assign(words,~U64(0));d[i].n=n;if(n&63)d[i].a.back()=(U64(1)<<(n&63))-1;t.maximum.fill(0);
  for(int j=0;j<n;j++)for(int p=0;p<127;p++){int k=bb[e].b[j].x[p];t.maximum[p]=max<int>(k,t.maximum[p]);for(int v=k;v<3;v++)t.at(p,v)[j>>6]|=U64(1)<<(j&63);}
 }rec(std::move(d));
}
}

~~~~~~


<a id="item-8da9077022c9"></a>

### astra_max_plane/seven19_bundle_exact.cpp

~~~~~~cpp
// Independent five-fold integer search by COMPLETE bundles rather than selecting single sheets in a row-by-row order. For every unidentified source bundle, grant its best pointwise score on every original point (different maximizers allowed), then require L genuine remaining sheets to cover that optimistic deficit on actual 3-cubes. A negative prefix or leaf is a rigorous contradiction.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include "seven19_two_planes.hpp"
#include <vector>
using namespace std;using U=uint64_t;using R=array<signed char,128>;using S=array<int,7>;using F=array<int,5>;struct B{R x{};array<int,3> ids{-1,-1,-1};};struct Bundle{vector<B>b;R mx{};};
int pc(int v){return __builtin_popcount((unsigned)v);}int N,A,L,K,ng;bool useAffine=false,useCsp=false;F old;R D;vector<F> q;vector<R> X;vector<int>dual,sing[5],tri;vector<vector<int>>perms;vector<S>sec;vector<unsigned char> local;array<int,7> pw;bool triangle(int g){for(int a:tri)if((a&g)==a)return true;return false;}
array<Bundle,5> bb;array<int,5> order;long long nodes[7]{},hits=0,nmask=0;vector<int>chosen;
bool optimistic(R const&s,int n){for(int j=0;j<128;j++)if(s[j]<0)return false;for(int i=0;i<n;i++){int v=0;S const&t=sec[i];for(int j=0;j<7;j++)v+=pw[j]*max(0,L-(int)s[t[j]]);if(!local[v]){if(i)swap(sec[i],sec[i/2]);return false;}}return true;}
void dfs(const R&s,int at){
 nodes[at]++;if(useAffine && !Native2::allow(s,at<ng))return;if(!optimistic(s,at==ng?(useAffine?0:sec.size()):at<=1?40:12))return;
 if(at==ng){hits++;if(hits<=5){cerr<<"possible "<<chosen.size();for(int v:chosen)cerr<<" "<<v;cerr<<"\n";}return;}
 int e=order[at];for(B const&b:bb[e].b){R q;for(int j=0;j<128;j++)q[j]=s[j]-b.x[j];int l=chosen.size();for(int x:b.ids)if(x>=0)chosen.push_back(x);dfs(q,at+1);chosen.resize(l);}
}
void build(int e,int pos,int req,int g,B &now){
 if(!req){bb[e].b.push_back(now);for(int j=0;j<128;j++)bb[e].mx[j]=max(bb[e].mx[j],now.x[j]);return;}
 for(int a=pos;a<(int)sing[e].size();a++){int i=sing[e][a],b=1<<q[i][e];if((g&b)||triangle(g|b))continue;now.ids[req-1]=i;for(int t=0;t<128;t++)now.x[t]+=X[i][t];build(e,a+1,req-1,g|b,now);for(int t=0;t<128;t++)now.x[t]-=X[i][t];now.ids[req-1]=-1;}
}
#include "seven19_bundle_csp.hpp"
void mask(int m){F d{},g=old;chosen.clear();R s{};for(int j=0;j<127;j++)s[j]=L-D[j];
 for(int b=m;b;b&=b-1){int i=dual[__builtin_ctz(b)];chosen.push_back(i);for(int e=0;e<5;e++)if(q[i][e]>=0){int x=1<<q[i][e];if(g[e]&x)return;g[e]|=x;d[e]++;}for(int j=0;j<128;j++)s[j]+=X[i][j];}
 for(auto h:g)if(triangle(h))return;int k=pc(m);for(int e=0;e<5;e++)k+=max(0,3-d[e]);if(k!=K)return;for(int i:chosen){bool ok=false;for(int e=0;e<5;e++)if(q[i][e]>=0&&d[e]<=3)ok=true;if(!ok)return;}ng=0;
 for(int e=0;e<5;e++){int r=max(0,3-d[e]);if(!r)continue;order[ng++]=e;bb[e]=Bundle();B b;build(e,0,r,g[e],b);if(bb[e].b.empty())return;R mx=bb[e].mx;for(int j=0;j<128;j++)s[j]+=mx[j];for(B&b:bb[e].b)for(int j=0;j<128;j++)b.x[j]=mx[j]-b.x[j];}
 sort(order.begin(),order.begin()+ng,[](int a,int b){return bb[a].b.size()<bb[b].b.size();});nmask++;if(useCsp)CSP::start(s);else dfs(s,0);
}
int main(int ac,char**av){assert(ac>=2);string d=av[1];string flag=ac>=3?string(av[ac-1]):"";useCsp=flag=="--csp"||flag=="--csp2";useAffine=flag=="--affine2"||flag=="--csp2";int G;ifstream f(d+"/input");f>>G>>L>>N>>A;K=14-L;for(int&i:old)f>>i;for(int j=0;j<127;j++){int v;f>>v;D[j]=v;}q.resize(N);X.resize(N);for(int i=0;i<N;i++){U a,b;f>>a>>b;int n=0,jj=-1;for(int e=0;e<5;e++){f>>q[i][e];if(q[i][e]>=0)n++,jj=e;}if(n==1)sing[jj].push_back(i);else{assert(n==2);dual.push_back(i);}for(int s=1;s<128;s++)X[i][s-1]=((s<64?a:b)>>(s%64))&1;}
 vector<int>ord(N);perms.resize(A,vector<int>(dual.size()));for(auto&h:perms){for(int&j:ord)f>>j;for(int j=0;j<dual.size();j++){h[j]=find(dual.begin(),dual.end(),ord[dual[j]])-dual.begin();assert(h[j]<dual.size());}}sec.resize(1701);for(S&c:sec)for(int&z:c)f>>z;reverse(sec.begin(),sec.end());
 int id[7][7],u=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)id[i][j]=u++;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)tri.push_back((1<<id[i][j])|(1<<id[i][k])|(1<<id[j][k]));int v=1;for(int j=0;j<7;j++)pw[j]=v,v*=L+1;local.resize(v);ifstream qf(d+"/qsub",ios::binary);qf.read((char*)local.data(),v);assert(qf);
 vector<int>masks;if((!useAffine&&!useCsp&&ac==3)||((useAffine||useCsp)&&ac==4)){ifstream h(av[2]);int m;while(h>>m)masks.push_back(m);}else for(int m=1;m<(1<<dual.size());m++){if(pc(m)>K||pc(m)<15-K)continue;bool ok=true;for(auto&p:perms){int z=0;for(int b=m;b;b&=b-1)z|=1<<p[__builtin_ctz(b)];if(z<m){ok=false;break;}}if(ok)masks.push_back(m);}
 for(int m:masks)mask(m);if(useCsp)cout<<"arc-consistent bundle CSP "<<CSP::calls<<" full propagation nodes; ";cout<<(useAffine?"native affine actual two-plane oracle ":"")<<"graph "<<G<<" K "<<K<<" exact physical complete-bundle masks "<<nmask<<"; nodes";for(int i=0;i<=5;i++)cout<<" "<<nodes[i];cout<<"; leaf selections passing all actual three-cubes "<<hits<<"\n";}

~~~~~~


<a id="item-2e1632eb0584"></a>

### astra_max_plane/seven19_canon_opt.py

~~~~~~py
"""Canonize (6,7,18) normal multisets under all 7! permutations. Reversible, exact; row order and point relabeling only."""
import sys
from pathlib import Path
from itertools import permutations,product
from collections import Counter,defaultdict
def canon(A):
 color=defaultdict(list)
 for i in range(7):
  key=(tuple(sorted((r[0],r[1+i],tuple(sorted(r[1:])))for r in A)),);color[key].append(i)
 cs=[color[k]for k in sorted(color)];cand=[]
 for t in product(*(permutations(c)for c in cs)):
  p=sum(t,());cand.append(tuple(sorted((r[0],)+tuple(r[i+1]for i in p)for r in A)))
 return min(cand)
def main(f,o):
 C={}
 for l in Path(f).read_text().splitlines():
  v=tuple(map(int,l.split()));A=tuple(v[i:i+8]for i in range(0,len(v),8));assert len(A)==18;key=canon(A);C.setdefault(key,0);C[key]+=1
 print('six opt classes',len(C),'labelled',sum(C.values()),'multiplicities',sorted(C.values()),flush=True)
 Path(o).write_text('\n'.join(' '.join(' '.join(map(str,r))for r in k)for k in C)+'\n')
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-b87f0f627027"></a>

### astra_max_plane/seven19_chain_batch.py

~~~~~~py
from pathlib import Path
import sys,subprocess,json,os,tempfile
import numpy as np
from seven19_chain_io import pkg
src,fr,graphs,od=sys.argv[1:5];ms=int(sys.argv[5])if len(sys.argv)>5 else 90000000
fs=sorted(Path(src).glob('type*/*.npz'),key=lambda f:f.stat().st_size)if graphs=='all'else sorted(Path(src).glob('g*.npz'),key=lambda f:f.stat().st_size)
if os.environ.get('SEVEN_SHARD'):
 a,b=map(int,os.environ['SEVEN_SHARD'].split('/'));fs=fs[a::b]
out=Path(od);out.mkdir(exist_ok=True,parents=True)
for f in fs:
 key=(f.parent.name+'-' if graphs=='all'else'')+f.stem;ff=Path(fr)/(f.parent.name if graphs=='all'else'')/(f.stem+'.json');dest=out/(key+'.log')
 if dest.exists():continue
 if ff.exists()and json.loads(ff.read_text())['st']=='NO':
  print(key,'DUAL_NO',flush=True);dest.write_text('DUAL_NO\n');continue
 with tempfile.TemporaryDirectory(dir='/tmp')as tmp:
  z=Path(tmp)/'input';ready=pkg(f,ff if ff.exists()else None,z)
  if not ready:msg='DUAL_NO\n'
  else:
   v=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chain'),str(z),'5000000',str(ms)],capture_output=True,text=True,check=True);msg=v.stdout;print(key,msg.strip(),flush=True)
  dest.write_text(msg)

~~~~~~


<a id="item-8299652be45c"></a>

### astra_max_plane/seven19_chain_fast.py

~~~~~~py
"""Exact range index to accelerate the homologous eight-label grouping search; no additional logical pruning."""
from pathlib import Path
import sys
s=(Path(__file__).with_name('seven19_native_chain.cpp')).read_text()
s=s.replace('void run(int l,const Sel&s)',r'''struct Ix{vector<int>pos,ix;};map<tuple<int,int,int,int>,Ix>dict;
const Ix&idx(int l,int j,int q,int axis){auto key=make_tuple(l,j,q,axis);if(dict.count(key))return dict[key];auto&w=dict[key];auto&v=ops(l,j,q);int m=0;for(auto&o:v)m=max(m,o.inc[axis]);w.pos.assign(m+2,0);for(auto&o:v)w.pos[o.inc[axis]+1]++;partial_sum(w.pos.begin(),w.pos.end(),w.pos.begin());auto z=w.pos;w.ix.resize(v.size());for(int i=0;i<v.size();i++)w.ix[z[v[i].inc[axis]]++]=i;return w;}
void run(int l,const Sel&s)''')
s=s.replace('vector<int>cur(n);Sel sub;',r'''vector<vector<const Ix*>>rx(m);vector<const vector<Op>*>zs(m);for(int i=0;i<m;i++){auto[j,q]=ss[i];auto&ops0=ops(l,j,q);zs[i]=&ops0;if(ops0.size()>=8){for(int a:axis)rx[i].push_back(&idx(l,j,q,a));}}
vector<int>cur(n);Sel sub;''')
s=s.replace('for(auto&z:ops(l,j,q)){auto size=sub.size();',r'''auto&v=*zs[i];int best=v.size(),off=0;const Ix*ix=nullptr;int lower[128],upper[128];for(int x=0;x<n;x++){lower[x]=lo[x]-cur[x]-ma[i+1][x];upper[x]=hi[x]-cur[x]-mi[i+1][x];if(!rx[i].empty()){auto &r=*rx[i][x];int ll=max(0,lower[x]),hh=min(int(r.pos.size())-2,upper[x]);if(ll>hh)return;int aa=r.pos[ll],bb=r.pos[hh+1];if(aa==bb)return;if(bb-aa<best){best=bb-aa;off=aa;ix=&r;}}}
for(int z0=0;z0<best;z0++){auto&z=v[ix?ix->ix[off+z0]:z0];bool ok=true;for(int x=0;x<n;x++){int c=z.inc[axis[x]];if(c<lower[x]||c>upper[x]){ok=false;break;}}if(!ok)continue;auto size=sub.size();''')
assert 'const Ix*ix=nullptr' in s
Path(sys.argv[1]).write_text(s)

~~~~~~


<a id="item-007a56beb9c5"></a>

### astra_max_plane/seven19_chain_io.py

~~~~~~py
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

~~~~~~


<a id="item-62f98e7533f2"></a>

### astra_max_plane/seven19_chain_race.py

~~~~~~py
"""Second-pass complete native count after order selecting on a capped pilot. A candidate is NO only if an entire uncapped-by-completion tree finishes."""
import sys,os,subprocess,json,tempfile
from pathlib import Path
import numpy as np
from seven19_chain_io import pkg
f,front,log=sys.argv[1:4];tries=int(sys.argv[4])if len(sys.argv)>4 else 7;cap=int(sys.argv[5])if len(sys.argv)>5 else 500000000;out=Path(log);rng=np.random.default_rng(741923+int(Path(f).parent.name[4:]))
with tempfile.TemporaryDirectory(dir='/tmp')as td:
 z=Path(td)/'raw'
 if not pkg(f,front if Path(front).exists()else None,z):out.write_text('DUAL_NO\n');print('DUAL_NO');sys.exit()
 txt=z.read_text().splitlines(keepends=True);base=list(map(int,txt[1].split()));orders=[base,base[::-1],base[::2]+base[1::2],base[1::2]+base[::2]]
 for k in range(tries):orders.append(rng.permutation(8).tolist())
 def run(o,ms):
  txt[1]=' '.join(map(str,o))+'\n';z.write_text(''.join(txt));st=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chainfast'),str(z),'100000000',str(ms)],capture_output=True,text=True,check=True).stdout;return st
 for o in orders[:tries]:
  st=run(o,min(2500000,cap));w=st.split()
  if 'OPEN'not in w:out.write_text('order '+' '.join(map(str,o))+'\n'+st);print(st.strip(),o,flush=True);sys.exit()
  # Lower work per fixed depth here is a heuristic; it never reports an unclosed tree as infeasible.
 for o in orders[:3]:
  st=run(o,cap)
  if 'OPEN'not in st.split():out.write_text('order '+' '.join(map(str,o))+'\n'+st);print(st.strip(),o,flush=True);sys.exit()
 out.write_text('OPEN\n')

~~~~~~


<a id="item-4f9eea3e450b"></a>

### astra_max_plane/seven19_charge_branch.py

~~~~~~py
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

~~~~~~


<a id="item-ddeca497ae57"></a>

### astra_max_plane/seven19_combine_minimized.py

~~~~~~py
"""Intersection of whole-M integer price residue tables, before a separate physical minimal-subcover test. Only omissions and coded geometric keys are combined: labelled orbit weights and free-slot numbers have to agree."""
from pathlib import Path
import sys
from seven19_response_minimal_terminal import check
def join(inp,p1,p2,out,k=12):
 def read(p):
  x=[tuple(map(int,l.split()))for l in Path(p).read_text().splitlines()];return {r[0]:r for r in x}
 a,b=read(p1),read(p2);both=sorted(a.keys()&b.keys());assert all(a[i]==b[i]for i in both);Path(out).write_text(''.join(' '.join(map(str,a[i]))+'\n'for i in both));z,c,lab=check(inp,out,int(k),False);print('integer physical keys intersection',len(both),'labelled',sum(a[j][2]for j in both),'remaining minimal high',len(z),z,flush=True);return z
if __name__=='__main__':join(*sys.argv[1:])

~~~~~~


<a id="item-fef764a11995"></a>

### astra_max_plane/seven19_conditioned_price_batch.py

~~~~~~py
"""Cold terminal ledger: binds each saved original-point price to its exact true row choice (including seed number), covers precisely the observed set of all 4D survivors, then independently checks against all labelled real original 7D directions. With --partial, audit present prices but DO NOT claim complete coverage."""
from pathlib import Path
import struct,sys,json
from seven19_seed_price_replay import replay
def go(raw,certs,tmp,*flags):
 p=Path(raw);k=int(p.name.split('-')[1]);g=int(p.name.split('-')[0]);a=list(struct.iter_unpack('<'+str(k)+'i',(p/'x.key').read_bytes()));ln=(p/'input').read_text().splitlines();N=int(ln[0].split()[2]);H=[int(q[0])+(int(q[1])<<64)for l in ln[2:2+N]for q in[l.split()]];ii={it[0]for it in struct.iter_unpack('<i',(p/'x.keep').read_bytes())}
 C=sorted((json.loads(f.read_text()),f)for f in []) # empty, then explicitly sort by index
 C=sorted([(json.loads(f.read_text()),f)for f in Path(certs).glob(f'{g}-*.json')],key=lambda a:a[0]['i']);assert len(C)==len(set(x['i']for x,f in C));ii0={x['i']for x,f in C};assert ii0<=ii
 if '--partial'not in flags:assert ii==ii0
 for o,f in C:
  i=o['i'];assert o['g']==g and o['K']==k and [str(H[j])for j in a[i]]==o['H'];replay(f,Path(tmp)/str(i))
 print('fully crossbound',len(C),'of',len(ii),'physically correct 4D cores',flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-7ac1a8d95727"></a>

### astra_max_plane/seven19_cramer_catalog.cpp

~~~~~~cpp
// Independent complete real seven-cube orbit catalog. Eight sorted signed Cramer numerators ≤14; denominator≤32. No numerical rank.
#include<bits/stdc++.h>
using namespace std;using V=array<int,9>;set<V>C;int a[8],hits[128],sums[128];long long tested=0;
bool full(int n){if(n<7)return false;array<array<int,7>,7>B{};int piv=0;for(int k=0;k<n;k++){array<int,7>v{};for(int j=0;j<7;j++)v[j]=(hits[k]>>j)&1;for(int j=0;j<7;j++)if(v[j]){if(!(piv>>j&1)){B[j]=v;piv|=1<<j;break;}int q=v[j],p=B[j][j];for(int h=j+1;h<7;h++)v[h]=(v[h]*p-q*B[j][h]+127*127)%127;v[j]=0;}if(piv==127)return true;}return false;}
void rec(int i,int lo,int sum){if(i==8){if(sum<2||sum>64||sum%2)return;int d=sum/2,g=d;for(auto x:a)g=gcd(g,abs(x));if(g!=1)return;int n=0;tested++;for(int s=1;s<128;s++){sums[s]=sums[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(sums[s]==d)hits[n++]=s;}if(!full(n))return;V v{d};copy(a,a+8,v.begin()+1);C.insert(v);return;}for(int x=lo;x<=14;x++){if(sum+x*(8-i)>64)break;if(sum+x+14*(7-i)<2)continue;a[i]=x;rec(i+1,x,sum+x);}}
int main(int ac,char**av){rec(0,-14,0);ifstream f(av[1]);string l;getline(f,l);set<V>W;while(getline(f,l)){istringstream s(l);V v;for(int&x:v)s>>x;W.insert(v);}cout<<"complete Cramer tuples "<<tested<<" maximal true orbits "<<C.size()<<" catalog "<<W.size()<<"\n";assert(C==W&&C.size()==5235);}

~~~~~~


<a id="item-f389896aa6bb"></a>

### astra_max_plane/seven19_cross_chart_frontier.py

~~~~~~py
"""Independently check all positive-5D source branching by maximal incidence rank and a fixed 9 by 9 coefficient grid, avoiding the arrangement line/intersection generator completely. Match every full orbit of canonical physical source sets against the saved original branch. Can be followed by independent original full-labelled price and grid terminal checks."""
import seven19_expand_twofold as E
from seven19_grid_twofold_checker import chart
from pathlib import Path
import json,sys,tempfile
def check(g,k,orig,dst):
 E.chart=chart;dst=Path(dst);E.run(g,k,dst);expected={tuple(json.loads(f.read_text())['H'])for f in Path(orig).glob(f'{g}_*.json')};got={tuple(json.loads(f.read_text())['H'])for f in dst.glob(f'{g}_*.json')};assert got==expected;print('separate bounded Cramer source chart: all',len(got),'endpoints crossbound',flush=True)
if __name__=='__main__':check(*sys.argv[1:])

~~~~~~


<a id="item-0c074483edf2"></a>

### astra_max_plane/seven19_crossbind_degrees.py

~~~~~~py
"""Classify original physical source sets independently found by the complete-bundle solver into full graph automorphism orbits; require exact agreement with the rowwise tree through all 1,701 true 3D sections."""
from pathlib import Path
import struct,sys
def go(src,k,dump):
 src=Path(src);k=int(k);l=(src/'input').read_text().splitlines();_,_,n,g,*_=map(int,l[0].split());A=[tuple(map(int,r.split()))for r in l[2+n:2+n+g]];assert len(A)==g
 def canon(q):return min(tuple(sorted(p[i]for i in q))for p in A)
 a=list(struct.iter_unpack(f'<{k}i',(src/'x.key').read_bytes()));b=[tuple(map(int,l.split()))for l in Path(dump).read_text().splitlines()];assert all(len(q)==k for q in b)and len(set(b))==len(b);C={canon(q)for q in a};D={canon(q)for q in b};assert len(a)==len(C) and C==D;print(f'crossbound all {len(a)} canonical true-3D cores, from {len(b)} independent integer-bundle leafs')
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-148497d06cca"></a>

### astra_max_plane/seven19_cycle_chord_features.py

~~~~~~py
"""Every 5-dimensional optimum containing a marked six-cycle must contain a genuine chord by FIVE17_CYCLE_CHORD_ZH. Turn this into a collection of simultaneous necessary capacities per parent graph, summarizing only by additive automorphism-orbit totals."""
from seven19_pair_template_graphs import get,F
from itertools import combinations
import numpy as np
class CycleChords:
 def __init__(self,g,aut):
  Y=get(g);left=set(Y);self.records=[];rhs=[]
  while left:
   e=next(iter(left));orb={tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in e))for p in aut};left-=orb;grp=[]
   for k in sorted(orb):
    blocks,fx,avail=Y[k];deg=[sum((fx>>s)&1 for s,(a,b)in enumerate(F)if i in(a,b))for i in range(6)]
    # Six edges, degree two, connected; reject two disjoint triangles.
    if deg!=[2]*6:continue
    graph={i:set()for i in range(6)}
    for j,(a,b)in enumerate(F):
     if fx>>j&1:graph[a].add(b);graph[b].add(a)
    reach={0}
    for _ in range(6):reach.update(set.union(*(graph[i]for i in reach)))
    if len(reach)<6:continue
    assert not avail;grp.append((np.array([[i in s for s in blocks]for i in range(8)],dtype=np.int16),[(i,j)for l,(i,j)in enumerate(F)if not fx>>l&1],[(i,j)for l,(i,j)in enumerate(F)if not fx>>l&1 and not graph[i]&graph[j]]))
   if grp:self.records.append(grp);rhs.extend((len(grp),2*len(grp)))
  self.rhs=rhs
 def apply(self,V):
  Z=[]
  for group in self.records:
   cost=np.zeros(len(V),dtype=np.int16);extra=np.zeros(len(V),dtype=np.int16)
   for B,L,diam in group:
    a=V[:,1:]@B;d=V[:,:1];nz=np.count_nonzero(a,axis=1);p=a==d;ch=np.zeros(len(V),dtype=bool)
    for i,j in L:ch|=(p[:,i]&p[:,j])
    cut=(nz==2)&(p.sum(axis=1)==2);dd=np.zeros(len(V),dtype=bool)
    for i,j in diam:dd|=(p[:,i]&p[:,j])
    cost+=cut&ch;extra+=cut.astype(np.int16)+(cut&dd)
   Z.extend((cost,extra))
  return np.stack(Z,axis=1)if Z else np.empty((len(V),0),dtype=np.int16)

~~~~~~


<a id="item-139f4f688dc9"></a>

### astra_max_plane/seven19_degree_four_replay.py

~~~~~~py
"""The two remaining nontrivial degree-five conditioned proofs. Specify broom (six cuts) or fork (seven cuts). Other branches in degree-five theorem have direct short geometric proofs respectively earlier verified exclusion of the degree-five 8-cut graph. All paths relative to this file; integer-only with no discovery solver.
 Example: OPENBLAS_NUM_THREADS=1 python -B astra_max_plane/seven19_degree_four_replay.py fork /tmp/retry-fork
"""
from pathlib import Path
import os,subprocess,sys
from seven19_six_responder_replay import run as rank6
from seven19_seven_responder_replay import go as rank7
from seven19_six_bundles import compile0
from seven19_seven_bundles import go as b7
from seven19_crossbind_degrees import go as cross
from seven19_conditioned_price_batch import go as verify
P=Path(__file__).resolve().parent
def main(kind,tmp):
 z=Path(tmp).resolve();z.mkdir(parents=True,exist_ok=True);assert kind in('broom','fork');g=220334080 if kind=='broom'else 220333088;p=g.bit_count();ks=range(6,13)if p==6 else range(5,8);expected={7:(32,2),8:(8,0)}if p==6 else {5:(136,66),6:(15,0)};fc=P/'certificate_examples';cs=fc/('seven19_broom'if p==6 else'seven19_double_fork');al=z/'case';al.write_text(f'{g} {p}\n');qq=z/'bounds';qq.mkdir(exist_ok=True);assert not(z/'generic-q7').exists()and not(z/'q7').exists()
 if p==7:rank7(z,g,5,7);b7(z)
 else:compile0(z)
 for a,b in [('seven19_response_local.cpp','local'),('seven19_response_local_independent.cpp','cross-local')]:subprocess.run(['c++','-std=c++17','-O2','-march=native',P/a,'-o',z/b],check=True)
 for k in ks:
  d=z/f'{g}-{k}';L=19-p-k
  if p==6:
   if k>6:os.environ['EULER_QSUB']=str(qq)
   rank6(z,al,k,str(g));os.link(d/'qsub',qq/f'q{L}')
  dmp=d/'all-bundles';env=dict(os.environ,EULER_BUNDLE_DUMP=str(dmp));subprocess.run([z/'bundle',d,'--csp'],env=env,check=True);cross(d,k,dmp);n3,n4=expected.get(k,(0,0));assert (d/'x.key').stat().st_size==4*k*n3
  if not n3:continue
  subprocess.run([sys.executable,'-B',P/'seven19_fourfold_local.py',d],check=True);subprocess.run([z/'local',d,str(L),'x'],check=True);assert(d/'x.keep').stat().st_size==4*n4;subprocess.run([z/'cross-local',d,str(L),'x'],check=True)
  if n4:verify(d,cs,z/'native')
 print('PASS full',kind,g,'with every physical surviving core checked and bound to its independent terminal')
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-002cc0f3a49d"></a>

### astra_max_plane/seven19_direct_fold_conflict.py

~~~~~~py
"""Check explicit proper local geometric obstructions among rows ALREADY fixed. This is not a dual and not an assertion-based omission. Local counts: 6D needs 18, 5D needs 17, 4D needs at least 15."""
from itertools import combinations
from seven19_seed_price_replay import E,CUT,cube
def reject(gs,B):
 for e in gs:
  d=cube^CUT[e];re=[i for i in range(8)if i!=e[1]];cuts={CUT[z]&d:z for z in combinations(re,2)};r=[h&d for h in B]
  if r.count(0)>1:return ['one-fold excess loss',e,r.count(0)]
  for h,edge in cuts.items():
   if r.count(h)>1:return ['one-fold repeated true cut',e,edge,r.count(h)]
  ed={cuts[q]for q in r if q in cuts}
  for tri in combinations(re,3):
   if all(t in ed for t in combinations(tri,2)):return ['one-fold genuine triangle',e,tri]
  for f in sorted(ed):
   df=d&(cube^CUT[f]);rr=[u for u in re if u!=f[1]];vals=[h&df for h in B];cs=[df&CUT[z]for z in combinations(rr,2)]
   if vals.count(0)>2:return ['two-fold excess loss',e,f,vals.count(0)]
   for z in cs:
    if vals.count(z)>2:return ['two-fold triple true cut',e,f,str(z),vals.count(z)]
 return None

~~~~~~


<a id="item-b449bb0a1477"></a>

### astra_max_plane/seven19_distance_fold_group.py

~~~~~~py
"""Integer relaxation of actual simultaneous contracted geometry. Unknown original system arbitrary: only its individual plane counts per automorphism orbit are projected. Search tree certified with integer prices. Positive is NOT original-system feasibility."""
from pathlib import Path
import sys,json,time,numpy as np
from seven19_high_quotient_light import Geo
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
def make(z,pr):
 a=np.load(z);G=Geo.__new__(Geo);G.t=t=int(a['t']);G.F=F=a['F'];G.D=D=a['D'];u=a['up'].copy()
 for h in json.load(open(pr))['proof']:
  y=np.zeros(len(D),dtype=np.int64)
  for j,c in h:y[j]=c
  u=G.proof(y,u);assert u is not None
 idx=np.flatnonzero(u);uu=u[idx];F=np.c_[F[:,idx].T,-np.eye(len(idx),dtype=int)[:,uu<t]];D=np.r_[D,-uu[uu<t]];return dict(target=D.tolist(),layers=[],options={'0':F.tolist()},profiles=[([],[(0,t)])]),idx
if __name__=='__main__':
 J,ix=make(*sys.argv[1:3]);print('group integer rows/columns',len(J['target']),len(ix),flush=True);f=Path(sys.argv[3]);z=solve(J,0,time.monotonic()+float(sys.argv[4]));f.write_text(json.dumps(z,separators=(',',':')));print(z['st'],z.get('nodes'),test(J,0,z['tree'])if z['st']=='NO'else '',flush=True)

~~~~~~


<a id="item-3d8a3d7cfb56"></a>

### astra_max_plane/seven19_double_cut_features.py

~~~~~~py
"""Individual, including nonmaximal, five-dimensional triangular quotas under each actual double-fold. A six-dimensional true graph is simple and triangle-free with at least seven edges, hence contracting its surviving edge leaves at least six DISTINCT real 5D edges. Forbidden exact six-supports remain forbidden whatever their multiplicity. On each further contraction, at most 17-f(d,7) internal actual cuts can vanish. No symmetry of the whole 7D cover."""
from itertools import permutations,combinations
from functools import cache
import numpy as np
def trans(x,p):return sum(1<<p[j]for j in range(8)if x>>j&1)
@cache
def bad6():
 from five17_six_support_replay import EX
 fs=list(combinations(range(6),2));B=set()
 for m in EX:
  es=[fs[i]for i in range(15)if m>>i&1]
  for p in permutations(range(6)):B.add(sum(1<<fs.index(tuple(sorted((p[i],p[j]))))for i,j in es))
 return B
class DoubleFeatures:
 def __init__(self,G,aut):
  from seven19_pair_template_graphs import blocks
  # Note: degree caps here use raw five-cuts only. Every legitimate projection can be folded further whether or not its remaining planes are maximal.
  B=bad6();f5=list(combinations(range(6),2));part=[];gg=[]
  def allpart(s):
   if not s:yield [];return
   i=s[0]
   for p in allpart(s[1:]):
    yield [[i]]+p
    for j in range(len(p)):yield [*p[:j],[i]+p[j],*p[j+1:]]
  for b in allpart(list(range(6))):
   d=len(b)-1
   if d not in(1,2,3,4):continue
   m=sum(1<<i for i,(u,v)in enumerate(f5)if any(u in s and v in s for s in b));part.append((m,17-{1:7,2:11,3:13,4:15}[d]))
  self.blks=[];D={};orbs={};records=[]
  def key(P,S,sg):
   # Every element of S is an UNordered pair of disjoint blocks represented by their bit masks; source P distinguishes sequentially labelled folds even if the partition is the same.
   h=(P,S,sg)
   if h not in orbs:
    o={(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in P)), tuple(sorted(tuple(sorted((trans(i,p),trans(j,p))))for i,j in S)),sg)for p in aut}
    v=min(o);orbs.update({a:v for a in o})
   return orbs[h]
  for pair in combinations(G,2):
   b=blocks(G,pair);ms=[sum(1<<q for q in s)for s in b];ed=[tuple(sorted((ms[i],ms[j])))for i,j in f5];q=[next(i for i,s in enumerate(b)if v in s)for v in range(8)];m0=sum(1<<f5.index(tuple(sorted((q[v],q[w]))))for v,w in G if(v,w)not in pair);assert m0.bit_count()==len(G)-2
   vals=[]
   def add(m,sg,need):
    h=key(pair,tuple(sorted(ed[j]for j in range(15)if m>>j&1)),sg);idx=D.setdefault(h,[len(D),0,0]);idx[1]+=need;idx[2]+=1;vals.append((idx[0],m,sg))
   # All listed F contain the fixed three (or more) projected original cut edges. For higher p empty range gracefully.
   for k in range(m0.bit_count(),7):
    for more in combinations([l for l in range(15)if not m0>>l&1],k-m0.bit_count()):
     F=m0+sum(1<<l for l in more);r=max(0,6-k)
     if k==6 and F in B:r=1
     if r:add(32767^F,1,r)
   for m,u in part:
    v=u-(m&m0).bit_count();assert v>=0
    add(m,-1,-v)
   self.blks.append(np.array([[k in s for s in b]for k in range(8)],dtype=np.int16));records.append(vals)
  lim=len(D);self.Dim=lim;rhs=np.zeros(lim,dtype=np.int32);N=rhs.copy();self.T=[]
  for ix,r,z in D.values():rhs[ix]=r;N[ix]=z
  self.scale=np.maximum(1,(N+99)//100);self.rhs=-((-rhs)//self.scale)
  for term in records:
   A=np.zeros((16,lim),dtype=np.int16)
   for k,m,sg in term:
    for j in range(15):
     if m>>j&1:A[1+j,k]+=sg
   self.T.append(A)
 def features(self,coef,d):
  E=list(combinations(range(6),2));out=np.zeros((len(coef),self.Dim),dtype=np.int16)
  for bm,L in zip(self.blks,self.T):
   a=coef@bm;good=((a==d).sum(axis=1)==2)&((a!=0).sum(axis=1)==2);j=np.zeros(len(coef),dtype=int)
   for k,(i,v)in enumerate(E):j[good&(a[:,i]==d)&(a[:,v]==d)]=1+k
   out+=L[j]
  return -((-out)//self.scale)

~~~~~~


<a id="item-bf180b271d35"></a>

### astra_max_plane/seven19_double_fold.py

~~~~~~py
"""A 17-sheet five-dimensional 7-cover after merging any two true cuts must retain at least 6 forced cut rows in every maximization."""
from pathlib import Path
from functools import cache
from itertools import permutations,combinations
import numpy as np
P=Path(__file__).parent
@cache
def catalog():
 R=set();F=P.parent/'astra_clifton4/real_orbits5.tsv'
 for l in F.read_text().splitlines():
  d,*v,_=map(int,l.split());a=tuple(sorted(v+[2*d-sum(v)]));R.add((d,a))
 Q=np.array([[(s>>i)&1 for i in range(6)]for s in range(1,32)]);X=[]
 for d,a in R:
  if a==(0,0,0,0,1,1):continue
  for v in set(permutations(a)):
   z=Q@v==d;X.append(sum(1<<j for j,x in enumerate(z)if x))
 V=np.array(X,dtype=np.int64);assert len(np.unique(V))==2614;return V
@cache
def cls(d,a):
 z=[0]
 for c in a[:5]:z+=[p+c for p in z]
 m=sum(1<<j for j,s in enumerate(z[1:])if s==d);return (2 if not m else int(not np.any((catalog()&m)==m)))
@cache
def merged(e,f):
 sc=[{i} for i in range(8)]
 for i,j in (e,f):
  bi=next(b for b in sc if i in b);bj=next(b for b in sc if j in b);sc.remove(bi);sc.remove(bj);sc.append(bi|bj)
 return tuple(tuple(sorted(a))for a in sc)
def c5(v,E):
 d,*a=v
 return [cls(d,tuple(sorted(sum(a[j]for j in B)for B in merged(e,f))))for e,f in combinations(E,2)]

~~~~~~


<a id="item-9b06a4c048cc"></a>

### astra_max_plane/seven19_double_trigger_inventory.py

~~~~~~py
"""All feasible collections of native two-trigger rows, without assuming a symmetric cover. Only 12 to 17 binary geometries survive the actual fold constraints in each of the four remaining non-perfect-matching 5-cut graphs. Enumerate every subset; calculate the minimum number of genuinely concrete rows needed across the five first contractions."""
from seven19_trigger_sources import gen,E,E7
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path
import sys,json

def go(m,out=None):
 gs=[e for i,e in enumerate(E)if m>>i&1];old,R=gen(gs);old0=list(old);A=[(h,j[0])for h,j in sorted(R.items())if sum(z>=0 for z in j[0])>=2];assert all(sum(z>=0 for z in v)==2 for h,v in A);tri={sum(1<<E7.index(e)for e in combinations(s,2))for s in combinations(range(7),3)};bf=[set()for _ in range(5)];ct=Counter();row=[]
 def dfs(k,listed):
  if k==len(A):
   counts=[(a&~b).bit_count()for a,b in zip(old,old0)];base=len(listed)+sum(max(0,3-v)for v in counts)
   if base<=14:ct[(len(listed),base)]+=1;row.append([list(listed),counts])
   return
  dfs(k+1,listed);vs=A[k][1];add=[]
  for j,v in enumerate(vs):
   if v<0:continue
   u=1<<v;hh=old[j]
   if hh&u:return
   if any(((hh|u)&t)==t for t in tri):return
   add.append((j,u))
  for j,u in add:old[j]|=u
  listed.append(k);dfs(k+1,listed);listed.pop()
  for j,u in add:old[j]^=u
 dfs(0,[]);print('two-trigger graph',m,'binary row count',len(A),'feasible subsets',sum(ct.values()),'strong concrete-row thresholds',dict(sorted(Counter({r:sum(z for (p,q),z in ct.items()if q==r)for _,r in ct}).items())),flush=True)
 if out:Path(out).write_text(json.dumps({'rows':[hex(h)for h,v in A],'subsets':row},separators=(',',':')))
if __name__=='__main__':
 for s in sys.argv[1:]:go(int(s))

~~~~~~


<a id="item-4d7648f8ce9d"></a>

### astra_max_plane/seven19_eight_branch_replay.py

~~~~~~py
"""Cold immediate/twofold-price replay. Reconstruct all globally maximal physical selected responders in every pair of folds, independently prove by <=2-denominator grid & verify individual whole-original 7D and actual positive 5D capacities. Uses the established hypothesis that there is no 19-cover with nine cuts, so an eight-cut system may be fully maximalized. Never requests an external solver."""
from pathlib import Path
import json,sys
import seven19_expand_twofold as E
from seven19_grid_twofold_checker import check,chart
from seven19_direct_fold_conflict import reject
from seven19_seed_price_replay import E as edges,CUT
def run(g,src,dst,level=2):
 g=int(g);l=int(level);src=Path(src);dst=Path(dst);dst.mkdir(exist_ok=True,parents=True);case=dst/'canonical-grid';orig=dst/'canonical-arrangements';E.run(g,l,orig);E.chart=chart;E.run(g,l,case)
 data=lambda p:{tuple(map(int,json.loads(f.read_text())['H']))for f in p.glob(f'{g}_*.json')}
 A=data(orig);S=data(case);assert S==A;G=[e for i,e in enumerate(edges)if g>>i&1];D={};c=0;n=0
 for ff in src.glob('*.json'):
  a=json.loads(ff.read_text());assert a['g']==g;H=tuple(map(int,a['H']));assert H not in D;D[H]=(ff,a)
 assert set(D)==S,(len(D),len(S))
 for j,(H,(f,a))in enumerate(sorted(D.items())):
  if 'why'in a:
   v=reject(G,[CUT[e]for e in G]+list(H));assert v and json.dumps(v)==json.dumps(a['why']);n+=1
  else:check(f,dst/'native'/str(j));c+=1
 print('All original source branches settled',g,c,'complete integer 7D+5D prices,',n,'direct genuine local violations, no branch absent.')
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-ccd66deb1ce0"></a>

### astra_max_plane/seven19_eight_five.py

~~~~~~py
"""Exact nonnegative prices on individual genuine five-dimensional boolean sections of the 10 surviving double-star cases. Discovery LP is disposable; certify with integer scalar products over ALL 2629 true maximal five-dimensional traces."""
from itertools import permutations
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import linprog
from seven19_backbone_local import parts
P=Path(__file__).resolve().parent
def catalog():
 a=np.array([[s>>i&1 for i in range(5)]for s in range(1,32)],dtype=np.int16);v=set()
 for ln in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
  d,*ww,b=map(int,ln.split())
  for w in set(permutations(ww)):
   z=a@w==d;v.add(tuple(z))
 y=np.array(sorted(v),dtype=np.int8);assert len(y)==2629;return y
def cfg():
 R=np.array([[min((z:=sum(p[i]for i in range(5)if m>>i&1)),255^z)-1 for m in range(1,32)]for p in parts(6)]);assert len(R)==266;return R
def calc(dir,g=178388992):
 p=Path(dir);x=np.fromfile(p/f'{g}.need',dtype=np.int8).reshape(-1,127);ind=np.fromfile(p/f'{g}.keep',dtype='<i4');F=catalog().astype('i4');sl=cfg();price={};open=[];hs=[0,12,3,2,3,12];harm=np.array([hs[j.bit_count()]for j in range(1,32)]);B=np.ones(len(F));G=F.astype(float)
 for k in ind:
  r=x[k][sl].astype('i4');found=False
  for j in np.argsort(-(r@harm)):
   z=r[j];res=linprog(-z,A_ub=G,b_ub=B,bounds=(0,None),method='highs-ds');assert res.success
   if res.fun>=-6.00000001:continue
   for scale in [60,1200,100000]:
    y=np.maximum(0,np.rint(res.x*scale)).astype('i4');margin=z@y-6*(F@y).max()
    if margin>0:price[str(k)]=[int(j),y.tolist(),int(margin)];found=True;break
   if found:break
  if not found:open.append(int(k))
  print('5-dimensional integer source capacities',int(k),'closed',found,'remaining processed',open,flush=True)
 (p/f'{g}.five.json').write_text(json.dumps(price,separators=(',',':')));print('actual five-dimensional native strict separation',len(price),len(ind),'open',open,flush=True)
if __name__=='__main__':calc(*sys.argv[1:])

~~~~~~


<a id="item-6f16ba20a9a1"></a>

### astra_max_plane/seven19_eight_independent.cpp

~~~~~~cpp
// Verify one explicitly recorded obstructed 15-point quotient for EVERY 9-sheet backbone not handed to the genuine 7D terminal; a different 2+3 split, not the original adaptive 5-to-1 branching. Last two sheets are decided by a submask closure lookup; all middle triples are exact integer signatures, canonicalized before use. Also checks that every local-3 survivor is accounted for exactly once.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;using T=array<signed char,127>;using S=array<unsigned char,15>;using W=array<int,5>;using K=uint64_t;template<typename A>void rd(ifstream&f,A*a,int n){f.read((char*)a,n*sizeof(A));assert(f);}int pc(int m){return __builtin_popcount((unsigned)m);}vector<int>by[32768];vector<array<int,15>>perm;unordered_map<K,char>m2,m3,m5;bool two(int a,int b){if(!a)return true;K k=((K)a<<15)|b;auto it=m2.find(k);if(it!=m2.end())return it->second;bool yes=0;int bit=__builtin_ctz(b?b:a);for(int x:by[b|1<<bit])if(!by[b|(a&~x)].empty()){yes=1;break;}if(m2.size()>1200000)m2.clear();return m2[k]=yes;}int mark(int x,int must){int b=0,n=INT32_MAX;while(x){int k=x&-x;x-=k;int t=by[must|k].size();if(t<n)n=t,b=k;}return b;}bool three(int a,int b,int c){if(!a)return true;K k=((K)a<<30)|((K)b<<15)|c;auto it=m3.find(k);if(it!=m3.end())return it->second;bool yes=0;int bt=mark(c?c:b?b:a,c);for(int x:by[c|bt])if(two((a&~x)|(b&x),(b&~x)|(c&x))){yes=true;break;}if(m3.size()>800000)m3.clear();return m3[k]=yes;}

using D6=array<int,6>;vector<array<int,3>>tt;bool six(D6 d){if(!d[0])return true;for(auto [a,b,c]:tt){if((d[3]&~a)||(d[4]&~b)||(d[5]&~c))continue;int r[3];for(int j=0;j<3;j++)r[j]=(d[j]&~a)|(d[j+1]&a&~b)|(d[j+2]&b&~c)|(d[j+3]&c);if(three(r[0],r[1],r[2]))return true;}return false;}
int main(int ac,char**av){string dir=av[1];ifstream f(dir+"/local4.dat",ios::binary);int n;rd(f,&n,1);vector<uint16_t>h(n);rd(f,h.data(),n);for(int m:h)for(int s=m;;s=(s-1)&m){by[s].push_back(m);if(!s)break;}array<S,1050>sl;rd(f,sl.data(),1050);for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++){int a=h[i],b=h[j],c=h[k];tt.push_back({a|b|c,(a&b)|(a&c)|(b&c),a&b&c});}for(int z=2;z<ac;z++){string g=av[z];ifstream rows(dir+"/"+g+".need",ios::binary),no(dir+"/"+g+".reject",ios::binary),yes(dir+"/"+g+".keep",ios::binary);assert(rows&&no&&yes);vector<T>d;T v;while(rows.read((char*)&v,127))d.push_back(v);set<int>all;for(int i=0;i<d.size();i++)all.insert(i);int y=0,nn=0;for(int i;yes.read((char*)&i,4);){assert(all.erase(i));y++;}for(int i;no.read((char*)&i,4);){int s;rd(no,&s,1);assert(all.erase(i)&&s>=0&&s<1050);D6 b{};for(int j=0;j<15;j++){int at=d[i][sl[s][j]];assert(at<=6&&at>=0);for(int q=0;q<at;q++)b[q]|=1<<j;}assert(!six(b));nn++;}assert(all.empty());cout<<"independent actual 3+3 split graph "<<g<<" local contradictions "<<nn<<" passed onwards "<<y<<endl;}}

~~~~~~


<a id="item-fdb0df4fa628"></a>

### astra_max_plane/seven19_eight_local.cpp

~~~~~~cpp
// Five slots on 15 points. All operations use exact integer demand layers, under an independently generated catalogue of genuine maximal 4D Boolean affine traces.
#include<array>
#include<vector>
#include<algorithm>
#include<cassert>
#include<cstdint>
#include<fstream>
#include<iostream>
#include<string>
#include<unordered_map>
using namespace std;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,15>;template<typename A>void read0(ifstream&f,A* a,int n){f.read((char*)a,sizeof(A)*n);assert(f);}vector<int>face,on[15],byMust[32768];int pc(int m){return __builtin_popcount((unsigned)m);}struct State{int m[6]{};};unordered_map<K,bool>memo[7];long long vis[7]{},miss[7]{};K putkey(const State&d,int n){K k=0;for(int j=0;j<15;j++){int c=0;for(int i=0;i<n;i++)c+=(d.m[i]>>j)&1;k|=(K)c<<(3*j);}return k;}
bool solve(State t,int n){if(!t.m[0])return true;if(!n || (n<6&&t.m[n]))return false;int need=t.m[0],must=t.m[n-1],tot=0;for(int i=0;i<n;i++)tot+=pc(t.m[i]);if(tot>8*n)return false;if(n==1){for(int m:byMust[must])return true;return false;}K ky=putkey(t,n);auto&ca=memo[n];auto it=ca.find(ky);if(it!=ca.end())return it->second;vis[n]++;bool yes=0;int mx=n-1;while(mx>=0&&!t.m[mx])--mx;vector<int>cand;int worst=999,p=-1;for(int h=t.m[mx];h;h&=h-1){int j=__builtin_ctz(h),ct=0;for(int m:byMust[must])if(m>>j&1&&pc(m&need)>=tot-8*(n-1))ct++;if(ct<worst)p=j,worst=ct;}if(worst){vector<pair<int,int>>rank;for(int m:byMust[must])if(m>>p&1&&pc(m&need)>=tot-8*(n-1)){int w=0;for(int j=0;j<n;j++)w+=(j+1)*(j+1)*pc(m&t.m[j]);rank.push_back({-w,m});}sort(rank.begin(),rank.end());for(auto[pr,m]:rank){State child;for(int i=0;i+1<n;i++)child.m[i]=(t.m[i]&~m)|(t.m[i+1]&m);if(solve(child,n-1)){yes=true;break;}}}if(!yes)miss[n]++;if(ca.size()>220000)ca.clear();ca.emplace(ky,yes);return yes;}
int main(int ac,char**av){assert(ac>=4);string root=av[1];ifstream q(root+"/local4.dat",ios::binary);int nf;read0(q,&nf,1);vector<uint16_t>w(nf);read0(q,w.data(),nf);for(int m:w){assert(pc(m)<=8);for(int t=m;;t=(t-1)&m){byMust[t].push_back(m);if(!t)break;}}array<S,1050>sl{};read0(q,sl.data(),1050);for(int z=2;z<ac;z++){string g=av[z];array<int,1050>index{};for(int si=0;si<1050;si++)index[si]=si;sl={};q.clear();q.seekg(4+2*nf,ios::beg);read0(q,sl.data(),1050);ofstream neg(root+"/"+g+".reject",ios::binary);ifstream fi(root+"/"+g+".need",ios::binary);assert(fi);ofstream out(root+"/"+g+".keep",ios::binary);array<int8_t,127>d;int n=0,y=0;for(;fi.read((char*)&d,127);n++){bool ok=true;for(int s=0;s<1050;s++){State t{};for(int j=0;j<15;j++){int v=d[sl[s][j]];assert(v>=0&&v<=6);for(int k=0;k<v;k++)t.m[k]|=1<<j;}if(!solve(t,6)){ok=0;neg.write((char*)&n,4);neg.write((char*)&index[s],4);if(s){swap(sl[s/3],sl[s]);swap(index[s/3],index[s]);}break;}}if(ok){out.write((char*)&n,4);y++;}}cout<<"physical graph "<<g<<" original eight responses all 1050 real 4D sections "<<n<<" -> "<<y<<endl;}}
~~~~~~


<a id="item-7076cdb089ab"></a>

### astra_max_plane/seven19_eight_native.cpp

~~~~~~cpp
// Catalogue and exact pricing of the six completely nonresponding original native sheets. Masks represent 127 real points and all 10 actual double-fold cut supplies. A temporary raw file can always be regenerated from sorted rational coefficient rows.
#include <cstdint>
#include <array>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
using namespace std;using U=uint64_t;using W=array<int,8>;struct __attribute__((packed)) D{U a,b;unsigned short bits;};using B=array<U,2>;static const D*P;static int N;extern "C" int load(const char*fn){int fd=open(fn,O_RDONLY);struct stat st{};assert(fd>=0&&!fstat(fd,&st)&&!(st.st_size%sizeof(D)));P=(D*)mmap(0,st.st_size,PROT_READ,MAP_PRIVATE,fd,0);assert(P!=MAP_FAILED);return N=st.st_size/sizeof(D);}extern "C" void getrows(int n,const int*ids,unsigned char*y){for(int i=0;i<n;i++){int j=ids[i];assert(j>=0&&j<N);auto&h=P[j];for(int s=1;s<128;s++)*y++=((s<64?h.a:h.b)>>(s%64))&1;for(int q=0;q<10;q++)*y++=(h.bits>>q)&1;}} extern "C" void prices(const int*y,int nb,int*idx,int*best){int lut[16][256]{};for(int i=0;i<16;i++)for(int b=1;b<256;b++){int j=8*i+__builtin_ctz(b);lut[i][b]=lut[i][b&(b-1)]+(j?y[j-1]:0);}int f[1024]{};for(int j=1;j<1024;j++)f[j]=f[j&(j-1)]+y[127+__builtin_ctz(j)];for(int x=0;x<nb;x++){int M=-1,a=N*(int64_t)x/nb,b=N*(int64_t)(x+1)/nb,jj=a;for(int i=a;i<b;i++){int s=f[P[i].bits];const unsigned char*u=(const unsigned char*)&P[i];for(int j=0;j<16;j++)s+=lut[j][u[j]];if(s>M)M=s,jj=i;}idx[x]=jj;best[x]=M;}}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf;f>>n>>nf;vector<B>F(nf),ff(15);for(auto&v:F)f>>v[0]>>v[1];for(auto&v:ff)f>>v[0]>>v[1];int nn=0;for(int t=0;t<n;t++){int sig,d;W a;f>>sig>>d;for(int&v:a)f>>v;assert(is_sorted(a.begin(),a.end()));do{int v[128]{};D b{};for(int j=1;j<128;j++){v[j]=v[j&(j-1)]+a[__builtin_ctz(j)];if(v[j]==d){if(j<64)b.a|=1ULL<<j;else b.b|=1ULL<<(j-64);}}bool ok=true;for(auto h:F)if(!((b.a&h[0])||(b.b&h[1]))){ok=false;break;}if(!ok)continue;for(int i=0;i<15;i++){int c=__builtin_popcountll(b.a&ff[i][0])+__builtin_popcountll(b.b&ff[i][1]);/* Intentionally allow previously nonresponding sheets to enlarge into true cuts: this is safe even for unnormalized covers. */if(i>=5&&c==16)b.bits|=1<<(i-5);}if(ok){o.write((const char*)&b,sizeof(b));nn++;}}while(next_permutation(a.begin(),a.end()));}cout<<"actual seven-dimensional original native raw sheets (single-fold cuts allowed on enlarging) "<<nn<<endl;}

~~~~~~


<a id="item-b5a317ce39e1"></a>

### astra_max_plane/seven19_eight_native.py

~~~~~~py
"""Recover broad nonresponding rows from original 1490 coefficient data. Final separation is integer; discovery restrictions and cached contributing columns are not treated as proof."""
from pathlib import Path
from itertools import combinations
import numpy as np,sys,ctypes,json
from scipy.optimize import linprog
from seven19_graph_transfer import forbidden_fold,E
P=Path(__file__).resolve().parent
rawtype=np.dtype([('a','<u8'),('b','<u8'),('f','<u2')])
def setup(r,g,base):
 G=[e for i,e in enumerate(E)if g>>i&1];s1=[sum(1<<s for s in range(1,128)if(s>>i^s>>j)&1==0)for i,j in G];s2=[u&v for u,v in combinations(s1,2)];F=sorted(set(forbidden_fold(g))|set(s2));kk=Path(base).read_text().splitlines();_,nf,*rest=map(int,kk[0].split());rows=kk[nf+1:];assert len(rows)==1490
 with (r/f'{g}.native-in').open('w')as f:
  print(len(rows),len(F),file=f)
  for v in F+s1+s2:print(v%(1<<64),v>>64,file=f)
  for ln in rows:print(ln,file=f)
 return s2
def native(r,g,base,check=False):
 s2=setup(r,g,base)
 if not (r/f'{g}.raw').exists():return
 cd=ctypes.CDLL(str(r/'native.so'));C=np.ctypeslib.ndpointer(dtype='int32',flags='C_CONTIGUOUS');cd.prices.argtypes=[C,ctypes.c_int,C,C];nn=cd.load(str(r/f'{g}.raw').encode());A=np.memmap(r/f'{g}.raw',dtype=rawtype,mode='r');assert len(A)==nn;NB=144;idx=np.zeros(NB,'i4');best=idx.copy()
 def get(ids):
  z=A[ids];ar=np.column_stack([z['a'],z['b']]);x=np.unpackbits(ar.copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];return np.column_stack([x,((z['f'][:,None]>>np.arange(10))&1)]).astype(float)
 L=np.fromfile(r/f'{g}.keep',dtype='<i4');req=np.fromfile(r/f'{g}.need','i1').reshape(-1,127);key=np.fromfile(r/f'{g}.key','<i4').reshape(-1,8);ss=[int(a,16)for a in(r/f'{g}.sources').read_text().splitlines()];prices={};ysfile=r/f'{g}.native-cert.json';cache=[];ids=np.unique(np.linspace(0,nn-1,1850,dtype=np.int32));AA=get(ids)
 for li in L:
  h=[ss[j]for j in key[li]];q=np.r_[req[li],[max(0,4-sum((x&f).bit_count()==16 for x in h))for f in s2]].astype('i4');sol=False
  if check:
   sol=False
   for y in json.loads(ysfile.read_text()).values():
    y=np.array(y,'i4');cd.prices(y,NB,idx,best);gap=q@y-6*max(best);sol|=gap>0
   print('native terminal',li,sol,flush=True);continue
  for y,m in cache:
   if q@y>6*m:sol=True;break
  for t in range(170):
   if sol:break
   B=np.c_[AA,-np.ones(len(AA))];v=linprog(np.r_[-q,6],A_ub=B,b_ub=np.zeros(len(B)),A_eq=[np.r_[np.ones(137),0]],b_eq=[1],bounds=(0,None),method='highs-ds');assert v.success
   if v.fun> -1e-8:break
   y=np.maximum(0,np.rint(v.x[:137]*200000)).astype('i4');cd.prices(y,NB,idx,best);M=max(best);gap=q@y-6*M
   if gap>0:cache.append((y.copy(),M));prices[str(li)]=y.tolist();sol=True;break
   add=np.unique(idx[best>v.x[-1]*200000-5]);Aadd=get(add);AA=np.unique(np.r_[AA,Aadd],axis=0)
  print('six nonresponding original7D sheets',li,'closed',sol,'learned',len(prices),'active',len(AA),'iterations',t,flush=True);ysfile.write_text(json.dumps(prices,separators=(',',':')))
if __name__=='__main__':native(Path(sys.argv[1]),int(sys.argv[2]),sys.argv[3],len(sys.argv)>4)

~~~~~~


<a id="item-140fc8bec784"></a>

### astra_max_plane/seven19_eight_response.py

~~~~~~py
"""Physical classification of systems with just eight responding original noncuts in a 5-cut graph. Keep every concrete eight-row source set, then test exact six arbitrary remaining sheets on every genuine small cube. No conjugacy assumption on original solution."""
from pathlib import Path
from itertools import combinations,permutations
import numpy as np,sys
from seven19_trigger_sources import gen,E,E7
from seven19_backbone_local import parts,faces
def canonical_maps(gs,trace):
 lab=tuple(range(8));S=set(gs);D={h:i for i,h in enumerate(trace)};maps=[]
 for p in permutations(lab):
  if {tuple(sorted((p[a],p[b])))for a,b in gs}!=S:continue
  tr=[]
  for s in range(1,128):
   h=sum(1<<p[j]for j in range(7)if s>>j&1);tr.append(min(255^h,h))
  maps.append([D[sum(1<<tr[j]for j in range(127)if h>>(j+1)&1)]for h in trace])
 return maps
def sources(g,rank=8):
 assert rank==8
 gs=[e for i,e in enumerate(E)if g>>i&1];old,R=gen(gs);H=sorted(R);V=[R[h][0]for h in H];A=[j for j,v in enumerate(V)if sum(x>=0 for x in v)==2];sing=[[j for j,v in enumerate(V)if sum(x>=0 for x in v)==1 and v[e]>=0]for e in range(5)];tri=[sum(1<<E7.index(q)for q in combinations(t,2))for t in combinations(range(7),3)];maps=canonical_maps(gs,H);family=set();raw=0;ls=[]
 for d in (7,8):
  for sub in combinations(A,d):
   mask=old.copy();feas=True
   for j in sub:
    for i,v in enumerate(V[j]):
     if v<0:continue
     if mask[i]>>v&1:feas=False;break
     mask[i]|=1<<v
    if not feas:break
   if not feas or any(x&t==t for x in mask for t in tri):continue
   rest=[i for i,x in enumerate(mask)if x.bit_count()<7]
   if d==8 and rest or d==7 and (len(rest)!=1 or mask[rest[0]].bit_count()!=6):continue
   if d==8:sups=[sub]
   else:
    e=rest[0];sups=[]
    for j in sing[e]:
     bit=1<<V[j][e]
     if mask[e]&bit or any((mask[e]|bit)&t==t for t in tri):continue
     sups.append(sub+(j,))
   for z in sups:
    raw+=1;key=tuple(sorted(z))
    if key in family:continue
    orb={tuple(sorted(t[j]for j in z))for t in maps};family|=orb;ls.append(min(orb))
 pts=range(1,128);D=np.asarray([7-sum((s>>a^s>>b)&1 for a,b in gs)for s in pts],dtype=np.int8);X=np.asarray([[h>>s&1 for s in pts]for h in H],dtype=np.int8)
 print('native graph',g,'genuine cut edges',gs,'8-trigger full source sets',raw,'automorphism order',len(maps),'orbits',len(ls),flush=True);assert raw==len(family)
 return sorted(ls),np.asarray(H,dtype=object),X,D,gs
def make(dir,gs):
 p=Path(dir);p.mkdir(exist_ok=True,parents=True);ff=faces();cf=[sum(7**j for j in range(7)if m>>j&1)for m in ff];s={0}
 for i in range(6):s={a+b for a in s for b in cf}
 u=np.zeros(7**7,dtype=np.uint8);u[list(s)]=1;v=u.reshape((7,)*7)
 for i in range(7):
  x=v.swapaxes(i,0)
  for t in range(5,-1,-1):x[t]|=x[t+1]
 three=np.array([[min((s:=sum(q[i]for i in range(3)if z>>i&1)),255^s)-1 for z in range(1,8)]for q in parts(4)]);power=np.array([7**i for i in range(7)])
 print('verified six-sheet genuine 3D demand profiles',u.sum(),flush=True)
 for gid in gs:
  keys,H,X,D,graph=sources(int(gid));cds=[sum(1<<j for j,(u,v)in enumerate(E)if e==(u,v))for e in graph];surv=[];survkey=[]
  for row in keys:
   req=np.maximum(0,D-X[list(row)].sum(axis=0));z=req.max()
   if z>6 or not np.all(u[req[three]@power]):continue
   surv.append(req);survkey.append(row)
  arr=np.asarray(surv,dtype=np.int8).reshape(-1,127);arr.tofile(p/(str(gid)+'.need'));np.asarray(survkey,dtype='<i4').tofile(p/(str(gid)+'.key'));(p/(str(gid)+'.sources')).write_text('\n'.join(map(hex,H))+'\n');print('ALL 1701 three-dimensional sections',gid,len(keys),'to',len(surv),flush=True)
if __name__=='__main__':make(sys.argv[1],sys.argv[2:])

~~~~~~


<a id="item-8b2ae9034ff6"></a>

### astra_max_plane/seven19_exact_six_features.py

~~~~~~py
"""Apply the exact (raw) five-dimensional c=6 template after *every* two-edge contraction in dimension seven. Rows hold also at c>6; no cover is assumed invariant."""
from itertools import combinations
import numpy as np
from seven19_pair_template_graphs import get,F
class ExactSix:
 def __init__(self,g,aut):
  MM=get(g);free=set(MM);rec=[];rhs=[]
  while free:
   e=min(free);o=sorted({tuple(sorted(tuple(sorted((p[x],p[y])))for x,y in e))for p in aut});free-=set(o);R=[]
   for k in o:
    blk,fx,avail=MM[k];n=fx.bit_count();S=np.array([[j in b for b in blk]for j in range(8)],dtype=np.int16);old=np.array([[int(bool(fx>>j&1)and i in pair)for j,pair in enumerate(F)]for i in range(6)]).sum(axis=1);R.append((S,old))
   h=len(o);rec.append(R);rhs.extend([h*(7-n),h*(70-10*n),h*(60-10*n),sum(4*(6-n)-42+int(sum(z))for _,z in R)])
  self.rec=rec;self.rhs=rhs
 def apply(self,V):
  n=len(V);out=[]
  for O in self.rec:
   ss=np.zeros((n,4),dtype=np.int16)
   for S,z in O:
    a=V[:,1:]@S;d=V[:,:1];k=np.count_nonzero(a,axis=1);h=(a==d).sum(axis=1);cut=((k==2)&(h==2)).astype(np.int16);E=np.all(3*a==d,axis=1);A=(k==4)&(h==3)&((a==-d).sum(axis=1)==1);bad=1-cut-E.astype(np.int16)-A.astype(np.int16);ss[:,0]+=cut+E;ss[:,1]+=10*cut+A;ss[:,2]+=10*cut-bad;ss[:,3]+=4*cut-h
   out.append(ss)
  return np.concatenate(out,axis=1)if out else np.empty((n,0),dtype=np.int16)

~~~~~~


<a id="item-67740104d82e"></a>

### astra_max_plane/seven19_expand_twofold.py

~~~~~~py
"""For the 8-true-cut stratum (no 9-true-cut solutions), without loss every noncut row is globally maximal: any enlargement to a ninth true cut would itself be impossible. Pick in turn a still uncovered genuine 5D new-cut requirement of a true twofold, then enumerate all chart lifts. Only label canonicalization is used for duplicate states, never symmetry imposed on the system. Return an explicit frontier for further original-point or simultaneous-quota certification."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json,sys
from seven19_seed_price_replay import E,CUT,oracle
from seven19_twofold_sources import chart,CUBE
@lru_cache(None)
def extreme(h):
 B={};M=8191
 while h:
  lo=h&-h;x=lo.bit_length()-1;h^=lo;v=[x>>j&1 for j in range(7)]
  for i in range(7):
   k=v[i]
   if not k:continue
   if i not in B:
    inv=pow(k,-1,M);B[i]=[(a*inv)%M for a in v]
    if len(B)==7:return True
    break
   v=[(a-k*b)%M for a,b in zip(v,B[i])]
 return False
def system(g,S):
 gs=[v for j,v in enumerate(E)if g>>j&1];B=[CUT[e]for e in gs]+list(S);pairs={}
 try:F=oracle(B,gs)|{CUBE^v for v in CUT.values()}
 except AssertionError:return None
 for e in gs:
  di=CUBE^CUT[e];rep=[u for u in range(8)if u!=e[1]];F1={CUT[q]&di:q for q in combinations(rep,2)};R=[F1[z]for h in B if(z:=h&di)in F1];ed=set(R)
  if any((i,j)in ed and(i,k)in ed and(j,k)in ed for i,j,k in combinations(rep,3)):return None
  for f in R:
   M,df,cm=chart(e,f);q=7-sum((h&df)in cm for h in B)
   if q>0:
    assert q==1;pairs[df]=(e,f,M)
 if not pairs:return []
 res=[]
 for df,(e,f,M)in pairs.items():
  h=[v for v in M if v not in S and extreme(v)and all(v&z for z in F)];res.append((len(h),e,f,sorted(h)))
 return min(res,key=lambda a:(a[0],a[1:3]))
def run(gg,depth,dst):
 g=int(gg);depth=int(depth);p=Path(dst);p.mkdir(exist_ok=True,parents=True);G={e for j,e in enumerate(E)if g>>j&1};assert len(G)==8
 maps=[]
 for perm in permutations(range(8)):
  if {tuple(sorted((perm[i],perm[j])))for i,j in G}!=G:continue
  m=[0]
  for i in range(7):m +=[u|1<<perm[i]for u in m]
  maps.append([min(v,255^v)for v in m])
 @lru_cache(None)
 def lift(h):
  q=[j for j in range(1,128)if h>>j&1];return [sum(1<<m[j]for j in q)for m in maps]
 def can(S):return min(tuple(sorted(P)) for P in zip(*(lift(h)for h in S)))if S else tuple()
 now={()};ended=set()
 for t in range(depth):
  nx=set();kills=0;cnt=0;size=[]
  for S in sorted(now):
   C=system(g,S)
   if C==[]:ended.add(S);continue
   if not C or not C[0]:kills+=1;continue
   count,e,f,hs=C;cnt+=count;size.append(count)
   for h in hs:nx.add(can(S+(h,)))
  print(g,'depth',t,'states',len(now),'direct none',kills,'raw next',cnt,'true frontier',len(nx),'fully supplied',len(ended),'domains range',min(size,default=0),max(size,default=0),flush=True);now=nx
 for i,S in enumerate(sorted(now|ended)):(p/f'{g}_{i}.json').write_text(json.dumps(dict(g=g,H=list(map(str,S))),separators=(',',':')))
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-3b97c68c5213"></a>

### astra_max_plane/seven19_fast_cert_audit.py

~~~~~~py
"""Replay every profile once. Many root proofs repeat a price; cache the all-labelled maxima by price and by layer signature, with 64-bit bound checks. Fallback independent exhaustive tree verifier. Do not trust counts from generator logs."""
from seven19_bulk_orbit_prices import get
from seven19_orbit_proof import test,pack
from pathlib import Path
from collections import Counter
import sys,json,gzip,numpy as np
def run(j,f,skip=()):
 J=get(j);M=json.load(gzip.open(f,'rt'));P=J['profiles'];assert sorted(map(int,M))==[k for k in range(len(P))if k not in skip];dims=np.array(J['target'],dtype=np.int64);p=len(J['layers']);rr=np.array(J['layers']);O=J['options'];cache={};n=0;easy=0
 for k,(e,prof)in enumerate(P):
  if k in skip:continue
  tr=M[str(k)]
  if tr[0]=='p':
   key=tuple(tuple(v)for v in tr[1]);D=np.r_[dims,-dims[:p]-np.array(e)[rr]]
   if key not in cache:
    w=np.zeros(len(D),dtype=np.int64);assert len({i for i,c in key})==len(key)and all(0<=i<len(w)and c>=0 for i,c in key)
    for i,c in key:w[i]=c
    assert sum(map(int,w))*max(10000,2*int(abs(D).max()))*20<2**61;v=w[:len(dims)].copy();v[:p]-=w[len(dims):];cache[key]=(w,v,{})
   w,v,dd=cache[key]
   for i,m in prof:
    if i not in dd:dd[i]=int((O[str(i)]@v).max())if len(O[str(i)])else None
   if all(dd[i]is not None for i,m in prof)and sum(m*dd[i]for i,m in prof)<int(D@w):n+=1;easy+=1;continue
  n+=test(J,k,tr)
 print('PASS',J['graph'],len(M),'profiles',n,'verified integer nodes',easy,'pooled leaves, independently applied',len(cache),'price families',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--subset':
  j,cert=sys.argv[2:4];M=json.load(gzip.open(cert,'rt'));n=len(get(j)['profiles']);run(j,cert,set(range(n))-set(map(int,M)));sys.exit()
 j,cert=sys.argv[1:3]
 if len(sys.argv)>3:pack(get(j),sys.argv[3],cert)
 run(j,cert)

~~~~~~


<a id="item-e4865e65491f"></a>

### astra_max_plane/seven19_final_five_replay.py

~~~~~~py
"""Proof of the two last five-cut graphs after the four-graph nine-row theorem. The latter has a separate self-contained end-to-end verifier seven19_response_subcover_replay.py. This one builds only small tables, no large raw angular catalogue. Optionally add --independent for a new exact geometry engine: branch on COMPLETE source bundles and grant the unselected source bundles independent best contributions on every physical point. The actual terminal options in every genuine 3-cube are still integer sheets. Optional positional normal file can replace a fresh generation of the 1490-normal aggregate."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go as make
from seven19_response_bounds import make as powers
from seven19_layer_caps import run as layer
from seven19_response_minimal_terminal import check as test
from seven19_trigger_breakpoints import test as verify_sources
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def run(path,base=None,ind=False,which=0):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 def cm(args):
  w=subprocess.run([str(i)for i in args],cwd=z,env=env,stdout=subprocess.PIPE,text=True,check=True).stdout;print(w,end='',flush=True);return w
 def cc(a,b):
  e=z/a;cm(['c++','-O3','-std=c++17',P/b,'-o',e]);return e
 if base is None:
  from seven19_five_graph_replay import run as orig
  from seven19_triple_loss_input import run as nor
  orig(z,[]);base=z/'normals';nor('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 early=cc('pruned','seven19_response_rank_early.cpp');lc=cc('four','seven19_response_local.cpp');ac=cc('four-split','seven19_response_local_independent.cpp');ver=cc('price','seven19_response_price_verify.cpp');other=cc('bundles','seven19_bundle_exact.cpp')if ind else None
 main=z/'3D';powers(main)
 for g,n10,nmask,price in[(57671680,92,32766,'seven19_cycle5_high3.txt'),(178388992,37,65518,'seven19_double_star_high20.txt')]:
  if which and which!=g:continue
  for k in (10,11,12):
   d=z/f'{g}-{k}';left=14-k;make(d,g,left);verify_sources(g,d/'input')
   for q in main.iterdir():os.link(q,d/q.name)
   w=cm([early,d,'minimal']);n=n10 if k==10 else 0;assert f'pass all 1701 sections {n}'in w
   if n:
    cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,left,'x']);out=cm([ac,d,left,'x']);assert f'local contradictions {n} passed onwards 0'in out
   if k>=11 and ind:
    w=cm([other,d]);assert 'leaf selections passing all actual three-cubes 0'in w
   if k==12:
    caps=z/f'caps{g}';rr=z/f'high{g}';layer(base,C/price,caps);w=cm([ver,d/'input','@'+str(caps),C/price,rr]);assert 'raw planes -1'in w
    bad,_,_=test(d/'input',rr,13);assert not bad
  print('PASS entire original cut graph',g,'is excluded; the proof of the ranks 8/9 is the shared nine-source theorem.',flush=True)
if __name__=='__main__':
 a=sys.argv[1:];ind='--independent'in a
 if ind:a.remove('--independent')
 wh=[x for x in a if x.startswith('--graph=')];which=int(wh[0].split('=')[1])if wh else 0
 if wh:a.remove(wh[0])
 run(*a,ind=ind,which=which)

~~~~~~


<a id="item-8ec459502b5f"></a>

### astra_max_plane/seven19_first_grid_check.py

~~~~~~py
"""Independent first-cut provider reconstruction and end-to-end integer replay for six- or seven-cut hypotheses.
For each endpoint T of the first-fold cut the affine split has one variable u. Every physical 0/1 incidence
is constant or singles out u in {-1,0,1}. Include an additional generic u=5 for all nonmaximal fibres.
Only previously proved empty-fold / inherited cycle exclusions are used before the direct genuine-conflict filter.
All other providers, including any outside the selected subset, remain free for the final capacity price.
"""
from itertools import combinations,permutations
from pathlib import Path
import sys,json
from functools import lru_cache
from seven19_grid_twofold_checker import blocks,maskclass,X,CUT,E,cube,check
from seven19_direct_fold_conflict import reject
def get(g):
 G=[q for k,q in enumerate(E)if g>>k&1];p=len(G);old=[CUT[e]for e in G];di=[cube^q for q in old];masks=[maskclass(d)for d in di];R=set();F=set(di)
 F.update(x&y for x,y in combinations(di,2))
 for d,ma in zip(di,masks):
  pairs=list(combinations([v[0]for v in blocks(d)],2));ed={ij for ij in pairs if d&CUT[ij] in [v&d for v in old]}
  for a,b in pairs:
   if (a,b)in ed or any(tuple(sorted((a,t)))in ed and tuple(sorted((b,t)))in ed for t in range(8)if t not in(a,b)):F.add(d^(d&CUT[a,b]))
  V=blocks(d);anchors=[v[0]for v in V];i,j=next(v for v in V if len(v)==2)
  for x,y in combinations(anchors,2):
   for t in (-1,0,1,5):
    c=[0]*8;c[x]+=1;c[y]+=1;c[i]-=t;c[j]+=t
    h=sum(1<<s for s in range(1,128)if sum(c[q]for q in range(7)if s>>q&1)==1)
    R.add(h)
 R.difference_update(CUT.values());R={h for h in R if all(h&f for f in F)}
 return G,old,di,masks,R
def heads(g):
 G,B,ds,mas,cols=get(g);ne=len(G);directions=[]
 for t,(d,ma)in enumerate(zip(ds,mas)):
  legal=[h for h in cols if(h&d)in ma]
  groups=[S for S in combinations(sorted(legal),8-ne)if reject(G,B+list(S))is None]
  directions.append((len(groups),t,groups))
 n,j,groups=min(directions);ge=set(G);group=[];labels=list(range(8))
 for v in permutations(labels):
  if {tuple(sorted((v[i],v[j])))for i,j in G}!=ge:continue
  def tr(s):
   m=sum(1<<v[i]for i in labels if s>>i&1);return (m^255)if m>>7 else m
  group.append(tuple(tr(s)for s in range(128)))
 def canonical(S):
  best=None
  for v in group:
   img=tuple(sorted(sum(1<<v[i]for i in range(1,128)if h>>i&1)for h in S))
   if best is None or img<best:best=img
  return best
 Z={canonical(S)for S in groups};print('independent split grid',g,len(cols),'possible true responders,',n,'initial candidate groups,',len(Z),'orbit representatives',flush=True);return Z
def run(mask,certs,tmp):
 g=int(mask);P=Path(certs);T=Path(tmp);T.mkdir(exist_ok=True,parents=True);S=heads(g);G=[u for j,u in enumerate(E)if g>>j&1];B=[CUT[u]for u in G];cert={}
 for f in P.glob('*.json'):
  z=json.loads(f.read_text());assert z['g']==g;t=tuple(map(int,z['H']));assert t not in cert;cert[t]=(f,z)
 assert set(cert)==S,(len(cert),len(S),list(S-set(cert))[:1])
 for j,(H,(f,z))in enumerate(sorted(cert.items())):
  if 'why'in z:why=reject(G,B+list(H));assert why and json.dumps(why)==json.dumps(z['why'])
  else:check(f,T/'native'/str(j))
 print('PASS first source physical original-cover whole branch',g,len(S),'complete terminals',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-f43c8326ec9b"></a>

### astra_max_plane/seven19_first_six_graph_replay.py

~~~~~~py
"""Rebuild from scratch full physical rows, all 1,701 quotients, all seven demand-downsets, and run both independent integer solvers for the first closed six-cut graph K1,5 disjoint K2. No witness cache and no seven-dimensional LP needed."""
from pathlib import Path
from seven19_six_responder_replay import run
from seven19_six_bundles import compile0
import subprocess,sys,os
P=Path(__file__).resolve().parent
G=220332033
def main(dst):
 p=Path(dst).resolve();p.mkdir(exist_ok=True,parents=True);assert not (p/'generic-q7').exists()
 al=p/'case';al.write_text(f'{G} 6\n') # only G is selected; complete original atlas NOT used by this proof
 compile0(p);out=[]
 for k in range(6,13):
  if k>6:os.environ['EULER_QSUB']=str(p/'bounds')
  run(p,al,k,str(G));d=p/f'{G}-{k}';left=13-k;q=p/'bounds';q.mkdir(exist_ok=True)
  os.link(d/'qsub',q/f'q{left}');c=(d/'count').read_text();assert c.rstrip().endswith('sections 0')
  re=subprocess.check_output([p/'bundle',d,'--csp'],text=True);assert re.rstrip().endswith('actual three-cubes 0');print(re,end='',flush=True);out.append(re)
 print('PASS first complete six-cut graph, two full integer enumerations, K=6..12')
if __name__=='__main__':main(sys.argv[1])

~~~~~~


<a id="item-ea8e4f80bb98"></a>

### astra_max_plane/seven19_five_graph_replay.py

~~~~~~py
"""From the seven-dimensional Cramer orbit list and native six-dimensional charge table, generate all 6414 spectral profiles, labelled options, and replay complete fixed-graph integer proof. Empty user-supplied directory, permit cold process to take minutes. Flags explicitly fixed."""
from pathlib import Path
import os,subprocess,sys,json,gzip
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';C=P/'certificate_examples'
def run(dest,gs):
 dest=Path(dest).resolve();dest.mkdir(exist_ok=True,parents=True);env=os.environ.copy()
 for k in list(env):
  if k.startswith('SEVEN_'):env.pop(k)
 env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',SEVEN_CHARGE_PATH=str(dest/'sixcharge'),SEVEN_SIX_TRUE_CUTS='7',SEVEN_NO_SIXCUT_LIFT='1',SEVEN_SEVERE_PAIR='1',SEVEN_TRIANGLE_ONLY='1')
 def cmd(a,f=None):subprocess.run(list(map(str,a)),cwd=dest,env=env,stdout=f,check=True)
 def comp(name,orig):
  exe=dest/name
  if exe.exists():return exe
  xp=dest/(name+'.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());xp.write_text(orig.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));cmd(['c++','-O2','-std=c++17',xp,'-o',exe]);return exe
 cf=P/'seven_augmented_orbits.tsv';cmd([comp('cramer',P/'seven19_cramer_catalog.cpp'),cf]);charge=dest/'sixcharge'
 if not charge.exists():
  with charge.open('w')as f:cmd([comp('charge',P/'seven_projected_charge.cpp'),cf,S/'classes.txt'],f)
 tab=dest/'walsh-q';spec=dest/'p5spectra'
 if not tab.exists():cmd([sys.executable,P/'seven19_walsh_tables.py',tab])
 if not spec.exists():
  with spec.open('w')as f:cmd([comp('walsh',P/'seven19_walsh_fast.cpp'),5,tab],f)
 assert len(spec.read_text().splitlines())==6414
 for g in gs:
  j=dest/f'g{g}.json';cert=C/f'seven19_p5_g{g}.json.gz'
  if (C/f'seven19_p5_g{g}_pointprices.json.gz').exists():
   from seven19_pointpriced_graded import regenerate
   regenerate(g,dest,tab,spec,env);continue
  if (C/f'seven19_p5_g{g}_stages.json.gz').exists():
   from seven19_general_graded import regenerate
   regenerate(g,dest,tab,spec,env);continue
  if not j.exists():cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,spec,j])
  if g==220332032:
   table=json.load(gzip.open(C/'seven19_p5_g220332032_grades.json.gz','rt'));base=spec.read_text().splitlines();js=[j]
   for tier,marks in [(1,''),(2,'2'),(3,'23')]:
    ix=table[tier][0];sub=dest/f'p5star-stage{tier}';sub.write_text(''.join(base[k]+'\n'for k in ix));env['SEVEN_MORE_SIX_GRAPH']='1';env['SEVEN_MARKED_LABELS']=marks;f=dest/f'g{g}-s{tier}.json'
    if not f.exists():cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,sub,f])
    js.append(f)
   env.pop('SEVEN_MARKED_LABELS');env.pop('SEVEN_MORE_SIX_GRAPH');cmd([sys.executable,P/'seven19_star_graded.py',*js])
  elif g==218103940:
   ss=dest/'p5spectra409';ss.write_text(spec.read_text().splitlines()[409]+'\n');env.update(SEVEN_MARKED_LABELS='0245',SEVEN_MORE_SIX_GRAPH='1');j2=dest/f'g{g}409.json';cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,ss,j2]);env.pop('SEVEN_MARKED_LABELS');env.pop('SEVEN_MORE_SIX_GRAPH');cmd([sys.executable,P/'seven19_p5_special.py',j,j2])
  else:cmd([sys.executable,P/'seven19_fast_cert_audit.py',j,cert])
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:]))or[220201088])

~~~~~~


<a id="item-abddefc8850f"></a>

### astra_max_plane/seven19_fivefold_dual.py

~~~~~~py
"""For each surviving nine-sheet backbone find a single six-block/5D quotient and a nonnegative integer price whose total requirement cannot be met by ANY five non-origin real affine 5D hyperplanes. Certificates are self-contained via 2629 real 5D maximal traces. Nonseparated candidates are reported, not ruled out."""
from seven19_backbone_local import parts
from pathlib import Path
from itertools import permutations
import numpy as np,sys,json
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
P=Path(__file__).resolve().parent
def go(dr,pre='local4raw_'):
 t=Path(dr);v=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);H=set();op=(P.parent/'astra_clifton4'/'real_orbits5.tsv').read_text().splitlines();
 for l in op:
  d,*a,_=map(int,l.split());co=tuple(a+[2*d-sum(a)]);V=np.array(sorted(set(permutations(co))),dtype=np.int16);y=(V@v.T==d);H|=set(map(tuple,y))
 assert len(H)==2629;A=np.array(sorted(H),dtype=np.int16);sp=np.array([[min((x:=sum(q[i]for i in range(5)if m>>i&1)),255^x)-1 for m in range(1,32)]for q in parts(6)],dtype=np.int32);assert len(sp)==266;T=np.load(t/'triples.npz');W=[T[q][:,:127]for q in 'abc'];D=T['d'][:127];b=len(W[2]);f=t/'fiveprices.json';good=json.loads(f.read_text())if f.exists()else {};cache=[np.array(z[1],dtype=np.int32)for z in good.values()];caps=[5*int((A@y).max())for y in cache];opp=0;uns=[];allq=0;B=csc_matrix(np.column_stack([A,-np.ones(len(A))]));E=np.r_[np.ones(31),0][None,:];
 for path in sorted(t.glob(pre+'*.i32')):
  c=int(path.stem[len(pre):]);cases=np.fromfile(path,dtype='<i4')
  for h in cases:
   allq+=1;k=str((c,int(h)));req=np.maximum(0,D-W[0][h//b]-W[1][c]-W[2][h%b])[sp];assert req.max()<=5
   if k in good:
    q,y=good[k];y=np.array(y);assert int(req[q]@y)>5*int((A@y).max());continue
   assert req.shape==(266,31)
   def chk(y):
    mx=5*int((A@y).max());rr=req@y-mx
    if rr.max()>0:
     j=int(rr.argmax());good[k]=[j,y.tolist()];f.write_text(json.dumps(good,separators=(',',':')));print('5D arbitrary-real residual LP strictly NO',c,h,j,'margin',int(rr[j]),flush=True);return True
    return False
   if any(chk(y)for y in cache):continue
   order=np.argsort(-(req**2).sum(axis=1));success=False
   for j in order:
    if max(req[j])==0:continue
    z=linprog(np.r_[-req[j].astype(float),5],A_ub=B,b_ub=np.zeros(len(A)),A_eq=E,b_eq=[1.],bounds=(0,None),method='highs');assert z.success;opp+=1
    if z.fun<-.000001:
     y=np.maximum(0,np.rint(z.x[:31]*100000)).astype(np.int32)
     if chk(y):cache.append(y);success=True;break
   if not success:uns.append((c,int(h)));print('no 5D LP separator',c,h,flush=True)
 print('all present',allq,'proved',allq-len(uns),'unseparated',uns,'LPs',opp,flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-e4caf8667469"></a>

### astra_max_plane/seven19_fivefold_input.py

~~~~~~py
from seven19_backbone_local import parts
from pathlib import Path
from itertools import permutations
import numpy as np,sys
p=Path(__file__).resolve().parent;r=Path(sys.argv[1]);V=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);H=set()
for l in (p.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
 d,*a,_=map(int,l.split());A=np.array(sorted(set(permutations(a+[2*d-sum(a)]))));Q=np.packbits(A@V.T==d,axis=1,bitorder='little').view('<u4').ravel();H.update(map(int,Q))
assert len(H)==2629;L=[[min((m:=sum(q[i]for i in range(5)if j>>i&1)),255^m)-1 for j in range(1,32)]for q in parts(6)];assert len(L)==266
with (r/'local5.dat').open('wb')as f:np.asarray(sorted(H),dtype='<u4').tofile(f);np.asarray(L,dtype='u1').tofile(f)

~~~~~~


<a id="item-299eba411436"></a>

### astra_max_plane/seven19_fivefold_local.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <map>
#include <string>
#include <vector>
using namespace std;using U=uint32_t;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,31>;using R=array<U,5>;int pc(U x){return __builtin_popcount(x);}template<typename A>void rd(ifstream&f,A*a,int n){f.read((char*)a,n*sizeof(A));assert(f);}vector<U>H;map<U,vector<U>>by;long long node,cap;const vector<U>& opts(U must){auto it=by.find(must);if(it!=by.end())return it->second;auto&z=by[must];for(U m:H)if((m&must)==must)z.push_back(m);return z;}int solve(R t,int n){if(!t[0])return 1;if(!n||(n<5&&t[n]))return 0;if(++node>cap)return -1;U req=t[0],fix=t[n-1];auto&opt=opts(fix);if(n==1)return !opt.empty();int mx=n-1,tot=0,sq=0;for(int i=0;i<n;i++){tot+=pc(t[i]);sq+=(2*i+1)*pc(t[i]);}while(!t[mx])mx--;if(tot>16*n||opt.empty())return 0;int p=-1;U gr=t[mx];int point[31]{},ub=0,ua=0;vector<pair<int,U>>can;for(U m:opt){int z=0;for(int i=0;i<n;i++)z+=pc(t[i]&m);ub=max(ub,z);int a=pc(m&req);ua=max(ua,a);if(a+16*(n-1)<tot||!(m&gr))continue;can.push_back({-z,m});for(U x=m&gr;x;x&=x-1)point[__builtin_ctz(x)]++;}if(n*ub<sq||n*ua<tot)return 0;int smallest=100000;for(U x=gr;x;x&=x-1){int j=__builtin_ctz(x);if(point[j]<smallest)p=j,smallest=point[j];}if(!smallest)return 0;sort(can.begin(),can.end());for(auto[w,m]:can)if(m>>p&1){R c{};for(int i=0;i<n-1;i++)c[i]=(t[i]&~m)|(t[i+1]&m);int v=solve(c,n-1);if(v)return v;}return 0;}
int main(int ac,char**av){assert(ac>=5);string root=av[1],pref=av[2];cap=atoll(av[3]);ifstream f(root+"/local.dat",ios::binary),q(root+"/local5.dat",ios::binary);int N[3];T D;rd(f,N,3);rd(f,&D,1);vector<T>X[3];for(int k=0;k<3;k++){X[k].resize(N[k]);rd(f,X[k].data(),N[k]);f.seekg(8*N[k],ios::cur);}H.resize(2629);rd(q,H.data(),2629);array<S,266>sl{};rd(q,sl.data(),266);long long printed=0;for(int jj=4;jj<ac;jj++){int c=atoi(av[jj]);ifstream src(root+"/"+pref+to_string(c)+".i32",ios::binary);if(!src)continue;int seen=0,el=0;for(int h;src.read((char*)&h,4);){int a=h/N[2],b=h%N[2];T d;for(int i=0;i<127;i++)d[i]=max(0,D[i]-X[0][a][i]-X[1][c][i]-X[2][b][i]);vector<R>tt(266);vector<pair<int,int>>o;for(int j=0;j<266;j++){int z=0;for(int i=0;i<31;i++){int v=d[sl[j][i]];z+=v*v;for(int t=0;t<v;t++)tt[j][t]|=U(1)<<i;}o.push_back({-z,j});}sort(o.begin(),o.end());bool no=0;for(auto[ww,j]:o){node=0;int st=solve(tt[j],5);if(!st){cout<<"NO "<<c<<' '<<h<<" slice "<<j<<" full exact nodes "<<node<<endl;el++;no=1;break;}}if(!no)cout<<"OPEN "<<c<<' '<<h<<endl;seen++;}cout<<"center "<<c<<" finite genuine five-dimensional obstructions "<<el<<'/'<<seen<<endl;}}

~~~~~~


<a id="item-330277fb7bbc"></a>

### astra_max_plane/seven19_folds_fulltemplates.py

~~~~~~py
from four15_real_templates import E,V,C,F
from itertools import permutations
from collections import Counter
from pathlib import Path
import numpy as np,sys
def go(fn,arr,mc):
 cy=[]
 for p in permutations(range(5)):
  dep=[min((q:=sum(1<<p[j]for j in range(5)if s>>j&1)),31^q)for s in range(16)];cy.append({h:sum(1<<dep[s]for s in V if h>>s&1)for h in F})
 f=open(fn);cod=lambda r:sum(int(v)<<(16*j) for j,v in enumerate(r));L=[];full=0;tail=0;idx=[C[E.index((0,1))],C[E.index((1,2))]]
 while line:=f.readline():
  g,orb,n=map(int,line.split());l=[C[i]for i in range(10)for j in range((g>>(2*i))&3)];assert len(l)==mc;U=[tuple(map(int,f.readline().split()))for k in range(n)];full+=n*orb
  for p in cy:
   head=sorted(p[h]for h in l)
   if any(h not in head for h in idx):continue
   for h in idx:head.remove(h)
   pre=tuple(head);L+= [pre+tuple(sorted(p[h]for h in w))for w in U]
 print('expanded before unique',len(L),'raw globally',full,flush=True);A=np.array(L,dtype=np.uint16);A=np.unique(A,axis=0);assert A.shape[1]==14;print('fixed survivor templates',A.shape,flush=True);np.save(arr,A)
if __name__=='__main__':go(sys.argv[1],sys.argv[2],int(sys.argv[3]))

~~~~~~


<a id="item-53b39a78ac57"></a>

### astra_max_plane/seven19_four_arm_complete_replay.py

~~~~~~py
"""Rebuild the seven-dimensional four-arm cut graph proof. No numerical optimization or solver. Optional arguments are a validated 1490-type aggregate normal file, and this graph's 8,700,229-record physical price catalogue. By default recomputes both. --quick permits sound 3D geometric prefix pruning for the 978,756,660 rank-10 count, with identical terminal physical set. --labelled also repeats the critical ranks 10/11 without any graph quotient and with a different traversal; significantly slower."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go as make
from seven19_rank_no_group import go as strip
from seven19_response_bounds import make as powers
from seven19_response_minimal_terminal import check as minimal
from seven19_trigger_breakpoints import test as verify_sources
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples';G=220266496
def run(path,base=None,atlas=None,labelled=False,quick=False):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 def cm(args):
  w=subprocess.run([str(i)for i in args],cwd=z,env=env,stdout=subprocess.PIPE,text=True,check=True).stdout;print(w,end='',flush=True);return w
 def cc(a,b):
  e=z/a;cm(['c++','-O3','-std=c++17',P/b,'-o',e]);return e
 if base is None:
  from seven19_five_graph_replay import run as orig
  from seven19_triple_loss_input import run as nor
  orig(z,[]);base=z/'normals';nor('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if atlas is None:
  setup(z,G,base);atlas=z/'native.raw';cm([cc('origin','seven19_eight_native.cpp'),z/f'{G}.native-in',atlas])
 else:atlas=Path(atlas).resolve()
 cnt=cc('unpruned','seven19_response_rank.cpp');early=cc('bounded','seven19_response_rank_early.cpp');lc=cc('true4D','seven19_response_local.cpp');ac=cc('true4D-independent','seven19_response_local_independent.cpp');ver=cc('true7D','seven19_response_price_verify.cpp')
 main=z/'3D';powers(main)
 def local(d,L,n):
  cm([sys.executable,P/'seven19_fourfold_local.py',d]);cm([lc,d,L,'x']);out=cm([ac,d,L,'x']);assert f'local contradictions {n} passed onwards 0' in out
 for k,raw,nr,n3 in [(8,0,0,0),(9,2357352,202248,665),(10,978756660,81870144,1),(11,None,None,0)]:
  d=z/f'r{k}';left=14-k;make(d,G,left);verify_sources(G,d/'input')
  for q in main.iterdir():os.link(q,d/q.name)
  if k<=10 and (not quick or k<10):
   w=cm([cnt,d]+(['minimal']if k==10 else []));assert f'labelled {raw} group reps {nr} pass all 1701 sections {n3}'in w
  else:
   w=cm([early,d,'minimal']);assert f'pass all 1701 sections {n3}'in w
  if n3:local(d,left,n3)
  if labelled and k>=10:
   d2=z/f'all-labels{k}';d2.mkdir();strip(d/'input',d2/'input');os.link(d/'qsub',d2/'qsub')
   for f in main.iterdir():os.link(f,d2/f.name)
   w=cm([early,d2,'minimal','reverse']);n=12 if k==10 else 0;assert f'pass all 1701 sections {n}'in w
   if n:local(d2,left,n)
 f=z/'after46';w=cm([ver,z/'r9/input',atlas,C/'seven19_four_arm_all46.txt',f]);assert 'open canonical 5528 of 8882 labelled 60303 min strict integer gap 1'in w and 'raw planes 8700229'in w
 assert f.read_bytes()==(C/'seven19_four_arm_survivors5528.tsv').read_bytes();bad,ccs,lab=minimal(z/'r9/input',f,12);assert not bad and [ccs[i,True]for i in(9,10,11)]==[406,967,460]
 print('PASS entire four-arm graph (2,1,1,1) is impossible for nineteen ordinary seven-dimensional hyperplanes covering seven times.')
if __name__=='__main__':
 a=sys.argv[1:];f='--labelled'in a;q='--quick'in a
 if q:a.remove('--quick')
 if f:a.remove('--labelled')
 run(*a,labelled=f,quick=q)

~~~~~~


<a id="item-e2b13ed471e3"></a>

### astra_max_plane/seven19_four_forest_replay.py

~~~~~~py
"""Recompute the 7D four-cut forest certificates with integer prices and exhaustive splits only. Reads precomputed prices, not a floating LP. For perfect matching a shorter true-six-fold counting corollary needs no tree. The six-dim actual-cut lemma is separate."""
from pathlib import Path
import os,subprocess,sys,numpy as np,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';CE=P/'certificate_examples'
def work(w,graphs):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',SEVEN_SIX_TRUE_CUTS='7')
 def run(q,fd=None):return subprocess.run(list(map(str,q)),cwd=w,env=env,stdout=fd,check=True)
 def compile(q,src):
  ex=w/q
  if not ex.exists()or not ex.stat().st_size or src.stat().st_mtime>ex.stat().st_mtime:
   sp=w/(q+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','-O2','-std=c++17','--param','ggc-min-expand=15','--param','ggc-min-heapsize=8000',sp,'-o',ex])
  return ex
 cf=P/'seven_augmented_orbits.tsv';run([compile('cramer',P/'seven19_cramer_catalog.cpp'),cf]);charge=w/'sixcharge';env['SEVEN_CHARGE_PATH']=str(charge)
 if not charge.exists():
  with charge.open('w')as f:run([compile('chargeexe',P/'seven_projected_charge.cpp'),cf,S/'classes.txt'],f)
 tbl=w/'walsh-q';pr=w/'spectra';run([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with pr.open('w')as f:run([compile('walsh',P/'seven19_walsh_fast.cpp'),4,tbl],f)
 assert len(pr.read_text().splitlines())==850
 gs=graphs or [44171264,184557568,201335296,206569472,218112000,219152384,220200960]
 for g in gs:
  dest=w/f'g{g}.json';cert=CE/('seven19_four_star_prices.json.gz'if g==220200960 else f'seven19_g{g}_strong7_prices.json.gz')
  assert cert.exists(),('no complete certificate registered',g)
  run([sys.executable,P/'seven19_graph4_collect.py',g,tbl,pr,dest]);run([sys.executable,P/'seven19_orbit_proof.py',dest,cert]);print('PASS',g,flush=True)
if __name__=='__main__':work(sys.argv[1],list(map(int,sys.argv[2:])))

~~~~~~


<a id="item-f6b3bf3b1f77"></a>

### astra_max_plane/seven19_four_frontier_features.py

~~~~~~py
"""All 4D diagonal quotients attain only the proven actual-cut frontier. Original 19 sheets, Z empty restrictions, C complete cuts, k=7: Z<=4, 3Z-C<=2, C+2Z<=20, C+3Z<=23. The last two are consequences of the true maximum including the exceptional (7,15) endpoint. If Z=4 then C<=11; split hit test is exact original trace cardinality on every quotient."""
from seven19_partition_constraints import allfold
import numpy as np

def constraints(J,profile,threshold=3):
 E=J['graph'];p=E.bit_count();oe=J['profiles'][profile][1];raw=np.concatenate([J['options'][str(i)][:,:127]for i,n in oe]);bits=np.packbits(raw,axis=1,bitorder='little').copy().view('<u8');A=[];d=[];q=np.array([n for i,n in oe]);codes=np.repeat(np.arange(len(oe)),[len(J['options'][str(i)])for i,n in oe]);idx=[np.where(codes==j)[0]for j in range(len(q))]
 for h,inner,_,b in allfold():
  z=(inner&E).bit_count()
  if b!=5 or z<threshold:continue
  h>>=1;size=np.bitwise_count(bits[:,0]&np.uint64(h%2**64))+np.bitwise_count(bits[:,1]&np.uint64(h>>64));lo=(size==0).astype(np.int16);hi=(size==8).astype(np.int16);assert np.all(size<=8)
  for a,y in ((-lo,z-4),(hi-3*lo,-2+3*z-(p-z)),(-hi-2*lo,(p-z)+2*z-20),(-hi-3*lo,(p-z)+3*z-23)):
   if sum(n*int(a[i].min())for n,i in zip(q,idx))>=y:continue
   A.append(a);d.append(y)
 return np.array(A,dtype=np.int16).reshape(-1,len(raw)),np.array(d,dtype=np.int64)

~~~~~~


<a id="item-2361bf7a7536"></a>

### astra_max_plane/seven19_four_sweep.py

~~~~~~py
"""Graph flag native sweep for four-cut strata. Grade-1..4 actual-cut capacities and the six-dimensional no-triangle/simplicity restrictions are enforced on the same columns. Heuristic limits return OPEN explicitly."""
from pathlib import Path
import sys,os,subprocess,tempfile,numpy as np
from itertools import permutations,combinations,product
from functools import cache
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven_pack_sat import charges
F=list(combinations(range(8),2));X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16);ly=np.array([min(i.bit_count(),8-i.bit_count())-1 for i in range(1,128)])
def sweep(g,tbl,pr,od,seccap,section=None):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tbl).read_text().splitlines()];E=[F[j]for j in range(28)if g>>j&1];assert len(E)==4;stamps=forbidden_fold(g);stmat=np.array([[(t>>s)&1 for t in stamps]for s in range(1,128)],dtype=np.int16);R=7-sum((X[:,i]+X[:,j]==1).astype(int)for i,j in E);tbls=[];F6=list(combinations(range(7),2));FF3=[tuple(F6.index(z)for z in combinations(y,2))for y in combinations(range(7),3)]
 for n in range(1,5):
  for edges in combinations(E,n):
   B=[{i}for i in range(8)]
   for i,j in edges:
    a=next(b for b in B if i in b);b=next(b for b in B if j in b);assert a is not b;B.remove(a);B.remove(b);B.append(a|b)
   M=np.array([[i in b for b in B]for i in range(8)],dtype=np.int16);old=[tuple(sorted((next(q for q,b in enumerate(B)if i in b),next(q for q,b in enumerate(B)if j in b)))) for i,j in E if (i,j)not in edges];assert all(a!=b for a,b in old)
   v=8-n;V=np.array([[(s>>i)&1 for i in range(v)] for s in range(1,1<<(v-1))],dtype=np.int16);target6=[];ubs=[]
   if n==1:
    fixed={F6.index(s)for s in old};dups=[(j,)for j in range(21) if j not in fixed]
    for s in dups+FF3:
     rr=[j for j in s if j not in fixed];target6.append(rr);ubs.append(1 if len(s)==1 else 2-len(set(s)&fixed))
   tbls.append((M,V,target6,ubs,n))
 target=np.array([3]*4+[4]*6+[6]*4+[5]);caps=[u for M,_,FQ,uu,q in tbls if q==1 for u in uu]
 @cache
 def each(i):
  B=[]
  for d,*a in H[I[i]]:B.extend((d,*v)for v in set(permutations(a)))
  Z=np.array(B,dtype=np.int16);H0=(X@Z[:,1:].T==Z[:,0]).T.astype(np.int16);ok=np.all(H0@stmat>0,axis=1);Z=Z[ok];H0=H0[ok];sz=len(Z);G=[];Q=[]
  for M,N,Qs,uu,n in tbls:
   z=Z[:,1:]@M;ds=Z[:,:1];s=np.sort(z,axis=1);G.append(np.all(s[:,:-2]==0,axis=1)&np.all(s[:,-2:]==ds,axis=1))
   if n==2:ok0=np.any(N@z.T==Z[:,0],axis=0);G[-1]=G[-1].astype(np.int16);G[-1][~ok0]=-2048
   if n==1:
    # Every cut extension allowed; the six-cube simple triangle-free graph must allow completing them simultaneously.
    N0=N@z.T==Z[:,0];P=[]
    for a,b in F6:
     zero=N[:,a]==N[:,b];P.append(~np.any(N0[zero],axis=0))
    P=np.stack(P,axis=1)
    for js in Qs:Q.append(P[:,js].any(axis=1))
  G=np.stack(G,axis=1);Q=np.stack(Q,axis=1);C=np.array([charges(tuple(row),E)for row in Z],dtype=np.int8);ok=(np.all(G>=0,axis=1)&np.all(C<2,axis=1)&np.all(Q[:,np.array(caps)==0]==0,axis=1));return Z[ok],H0[ok],G[ok].astype(np.int8),Q[ok].astype(np.int8),(C[ok]>0).astype(np.int8)
 od=Path(od);od.mkdir(exist_ok=True,parents=True);D0=Path(pr).read_text().splitlines();sheet_lim=int(os.environ.get('C4_GRAPH_CAP','60000000'));lo,hi=(0,len(D0))if not section else section
 rng=np.random.default_rng(4765)
 def case(k):
  fn=od/f'pr{k:04d}.out'
  if fn.exists():return
  a,b=D0[k].split('|');ex=np.array(list(map(int,a.split())));pr0=[tuple(map(int,el.split(':')))for el in b.split()];data=[each(i)for i,n in pr0]
  if any(len(v[0])==0 for v in data):fn.write_text('NO no candidate geometry\n');return
  V,A,G,Q,C=map(np.concatenate,zip(*data));q=np.array([n for i,n in pr0]);T=np.concatenate([np.full(len(v[0]),t)for t,v in enumerate(data)]);U=q[T].copy();U[np.any(G[:,:4],axis=1)]=1
  # True one-folding realizations cannot repeat on a fixed residual cut, by simplicity. It is safe also for nonmax original traces carrying the same e.
  w=np.c_[A,-A,G,-Q,-C].T.astype(np.int16);D=np.r_[R,-R-ex[ly],target,-np.array(caps),[-2]*4];perm=np.array(list(product(range(3),repeat=4)),dtype=np.int16);aa=perm@G[:,:4].T;dd=perm@target[:4];# few inexpensive combined-grade directions
  W=np.vstack([w,aa]);RR=np.r_[D,dd];grp=[T==i for i in range(len(q))]
  for it in range(3):
   on=U>0
   if any(not np.any(on&v)for v in grp):fn.write_text('NO no group\n');return
   mt=np.stack([W[:,on&v].max(axis=1)for v in grp],axis=1);bud=mt@q-RR
   if min(bud)<0:fn.write_text('NO joint support capacity\n');return
   for mx,row,c in zip(mt,W,bud):
    fee=mx[T]-row;U=np.minimum(U,np.where(fee>0,c//np.maximum(1,fee),15))
   if np.array_equal(on,U>0):break
  ix=np.flatnonzero(U);mini=w[:,ix].min(axis=1);w-=mini[:,None];D-=15*mini;on=D>0;w=w[on];D=D[on];Z=np.packbits(np.c_[A,np.zeros(len(A),dtype=np.int8)],axis=1,bitorder='little').view('<u8')
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   dest=Path(td)/'case'
   with dest.open('w')as fp:
    print(g,15,len(ix),len(w),len(q),file=fp);print(*(map(int,os.environ['C4_MARK_ORDER'])if os.environ.get('C4_MARK_ORDER')else range(8)),file=fp);print(*R,file=fp);print(*D,file=fp);print(*q,file=fp)
    for j in ix:print(j,U[j],T[j],*V[j],*Z[j],*w[:,j],file=fp)
   s=subprocess.run([os.environ.get('SEVEN4_EXE','/tmp/s19twin'),dest,'5000000',str(seccap)],capture_output=True,text=True,check=True).stdout
   if 'YES'in s:
    ids=list(map(int,next(l for l in s.splitlines()if l.startswith('YES ')).split()[1:]));assert min(A[ids].sum(axis=0)-R)>=0;import json
    (Path(__file__).parent/'certificate_examples/small7_k7_m19_four_g.json').write_text(json.dumps([(1,*(int(i in e)for i in range(8)))for e in E]+[tuple(map(int,V[j]))for j in ids])+'\n')
   fn.write_text(s)
  print(k,s.strip(),flush=True)
 for k in range(lo,hi):case(k)
if __name__=='__main__':sweep(int(sys.argv[1]),*sys.argv[2:5],int(sys.argv[5]),tuple(map(int,sys.argv[6:8]))if len(sys.argv)>6 else None)

~~~~~~


<a id="item-d4250df07e4c"></a>

### astra_max_plane/seven19_fourcut_prices.py

~~~~~~py
"""Necessary all-subset capacities on both 4D matching quotients, from labelled coverable cut graphs. Preserves the exact 7 incidences at unaffected singleton coordinates in a zero-excess native spectrum. This is not an assumption that the cover or its 4D projection is symmetric."""
from pathlib import Path
from itertools import combinations,permutations
import numpy as np
E=list(combinations(range(8),2));D=list(combinations(range(5),2));
def targets(J,profile,catalog):
 g=J['graph'];edges=[e for j,e in enumerate(E)if g>>j&1];assert len(edges)==5 and J['profiles'][profile][0][0]==0 and len(J['layers'])==127
 src=np.concatenate([J['options'][str(i)][:,:127]for i,n in J['profiles'][profile][1]]);N=len(src);V=[(i,)for i in range(5)]+D
 # The fixed catalogue marked precisely its first two labels.
 A=[]
 for p in permutations(range(5)):
  if set(p[:2])!={0,1}:continue
  A.append([D.index(tuple(sorted((p[i],p[j]))))for i,j in D]);
 L=set()
 for row in Path(catalog).read_text().splitlines():
  c,mask,orb,hit,*w=map(int,row.split());
  if not hit:continue
  for u in A:
   v=[0]*10
   for i,z in enumerate(u):v[z]=(mask>>(2*i))&3
   L.add(tuple(v))
 X=np.array(sorted(L),dtype=np.int16);assert len(X)==12142+7483+3846+783
 U=np.array([[(i>>k)&1 for k in range(10)]for i in range(1,1024)],dtype=np.int16);cuts=[sum(1<<j for j,I in enumerate(V)if len(set(I)&set(e))==1)for e in D];out=[];rhs=[]
 for match in combinations(edges,3):
  covered=set().union(*map(set,match));
  if len(covered)!=6:continue
  parts=[(i,)for i in range(8)if i not in covered]+list(match);assert len(parts)==5
  def point(I):
   x=sum(1<<j for i in I for j in parts[i]);x=min(x,255-x);assert 1<=x<=127;return x-1
  zidx=[point(I)for I in V];native=src[:,zidx]@(1<<np.arange(15,dtype=np.int64));W=np.stack([(native==v).astype(np.int64)for v in cuts]);fixed=np.zeros(10,dtype=np.int16)
  for e in edges:
   p,q=[next(i for i,s in enumerate(parts)if x in s)for x in e];
   if p!=q:fixed[D.index(tuple(sorted((p,q))))]+=1
  Y=X[(X>=fixed).all(axis=1)]-fixed;assert len(Y)>0
  for j in range(0,len(U),60):
   u=U[j:j+60];s=Y@u.T;weights=u@W;allv=np.r_[weights,-weights].astype(np.int16);r=np.r_[s.min(axis=0),-s.max(axis=0)];out.extend(allv);rhs.extend(r)
 print('four-cut quotients',len(out)//2046,'labelled graph costs',len(out),flush=True);return np.array(out,dtype=np.int16),np.array(rhs,dtype=np.int64)

~~~~~~


<a id="item-ba663974f4a3"></a>

### astra_max_plane/seven19_fourfold_independent.cpp

~~~~~~cpp
// Verify one explicitly recorded obstructed 15-point quotient for EVERY 9-sheet backbone not handed to the genuine 7D terminal; a different 2+3 split, not the original adaptive 5-to-1 branching. Last two sheets are decided by a submask closure lookup; all middle triples are exact integer signatures, canonicalized before use. Also checks that every local-3 survivor is accounted for exactly once.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;using T=array<signed char,127>;using S=array<unsigned char,15>;using W=array<int,5>;using K=uint64_t;template<typename A>void rd(ifstream&f,A*a,int n){f.read((char*)a,n*sizeof(A));assert(f);}int pc(int m){return __builtin_popcount((unsigned)m);}vector<int>by[32768];vector<array<int,15>>perm;unordered_map<K,char>m2,m3,m5;bool two(int a,int b){if(!a)return true;K k=((K)a<<15)|b;auto it=m2.find(k);if(it!=m2.end())return it->second;bool yes=0;int bit=__builtin_ctz(b?b:a);for(int x:by[b|1<<bit])if(!by[b|(a&~x)].empty()){yes=1;break;}if(m2.size()>1200000)m2.clear();return m2[k]=yes;}int mark(int x,int must){int b=0,n=INT32_MAX;while(x){int k=x&-x;x-=k;int t=by[must|k].size();if(t<n)n=t,b=k;}return b;}bool three(int a,int b,int c){if(!a)return true;K k=((K)a<<30)|((K)b<<15)|c;auto it=m3.find(k);if(it!=m3.end())return it->second;bool yes=0;int bt=mark(c?c:b?b:a,c);for(int x:by[c|bt])if(two((a&~x)|(b&x),(b&~x)|(c&x))){yes=true;break;}if(m3.size()>800000)m3.clear();return m3[k]=yes;}
// Obtain a canonical orbit identifier of an actual demand vector; the feasibility solver itself is run on the input demand the first time its complete orbit is encountered.
K canonical(W w){K best=~K(0);for(auto pp:perm){K k=0;for(int j=0;j<15;j++){int v=0;for(int u:w)v+=u>>j&1;k|=(K)v<<(3*pp[j]);}best=min(best,k);}return best;}
bool five(W q){if(!q[0])return true;auto k=canonical(q);auto it=m5.find(k);if(it!=m5.end())return it->second;int hi=4;while(!q[hi])hi--;int bt=mark(q[hi],q[4]);bool yes=false;for(int x:by[q[4]|bt]){array<int,4>r;for(int j=0;j<4;j++)r[j]=(q[j]&~x)|(q[j+1]&x);if(!r[0]){yes=1;break;}int h=3;while(!r[h])h--;int s=mark(r[h],r[3]);for(int y:by[r[3]|s])if(three((r[0]&~y)|(r[1]&y),(r[1]&~y)|(r[2]&y),(r[2]&~y)|(r[3]&y))){yes=1;break;}if(yes)break;}return m5[k]=yes;}
int main(int ac,char**av){assert(ac>=3);string dir=av[1];ifstream f(dir+"/local.dat",ios::binary),q(dir+"/local4.dat",ios::binary);int n[3],N;T d;rd(f,n,3);rd(f,&d,1);vector<T>x[3];for(int j=0;j<3;j++){x[j].resize(n[j]);rd(f,x[j].data(),n[j]);f.seekg(8*n[j],ios::cur);}rd(q,&N,1);vector<uint16_t>h(N);rd(q,h.data(),N);for(int v:h)for(int b=v;;b=(b-1)&v){by[b].push_back(v);if(!b)break;}array<S,1050>sl;rd(q,sl.data(),1050);array<int,5>a{0,1,2,3,4};do{array<int,15>p;for(int s=1;s<16;s++){int v=0;for(int i=0;i<4;i++)if(s>>i&1)v|=1<<a[i];p[s-1]=min(v,31^v)-1;}perm.push_back(p);}while(next_permutation(a.begin(),a.end()));int total=0,hold=0;for(int z=2;z<ac;z++){int c=atoi(av[z]);ifstream l(dir+"/local"+to_string(c)+".i32",ios::binary),e(dir+"/local4raw_"+to_string(c)+".i32",ios::binary),r(dir+"/reject4_"+to_string(c)+".bin",ios::binary);assert(l&&r&&e);set<int>go;for(int v;l.read((char*)&v,4);)assert(go.insert(v).second);for(int v;e.read((char*)&v,4);)assert(go.erase(v)),hold++;int nr=0;for(int v;r.read((char*)&v,4);){int j;rd(r,&j,1);assert(go.erase(v)==1&&j>=0&&j<1050);int u=v/n[2],w=v%n[2];W result{};for(int i=0;i<15;i++){int s=sl[j][i],need=max(0,d[s]-x[0][u][s]-x[1][c][s]-x[2][w][s]);assert(need<=5);for(int v=0;v<need;v++)result[v]|=1<<i;}assert(!five(result));nr++;}assert(go.empty());total+=nr;cout<<"independent two + three sheet test center "<<c<<" exact obstruction slices "<<nr<<" total distinct 4D demand symmetries "<<m5.size()<<endl;}cout<<"PASS independent 4D 2+3 accounting: exact obstructed "<<total<<" handed to native terminal "<<hold<<endl;}

~~~~~~


<a id="item-1a1e8a29362b"></a>

### astra_max_plane/seven19_fourfold_local.cpp

~~~~~~cpp
// Five slots on 15 points. All operations use exact integer demand layers, under an independently generated catalogue of genuine maximal 4D Boolean affine traces.
#include<array>
#include<vector>
#include<algorithm>
#include<cassert>
#include<cstdint>
#include<fstream>
#include<iostream>
#include<string>
#include<unordered_map>
using namespace std;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,15>;template<typename A>void read0(ifstream&f,A* a,int n){f.read((char*)a,sizeof(A)*n);assert(f);}vector<int>face,on[15],byMust[32768];int pc(int m){return __builtin_popcount((unsigned)m);}struct State{int m[5]{};};unordered_map<K,bool>memo[6];long long vis[6]{},miss[6]{};K putkey(const State&d,int n){K k=0;for(int j=0;j<15;j++){int c=0;for(int i=0;i<n;i++)c+=(d.m[i]>>j)&1;k|=(K)c<<(3*j);}return k;}
bool solve(State t,int n){if(!t.m[0])return true;if(!n || (n<5&&t.m[n]))return false;int need=t.m[0],must=t.m[n-1],tot=0;for(int i=0;i<n;i++)tot+=pc(t.m[i]);if(tot>8*n)return false;if(n==1){for(int m:byMust[must])return true;return false;}K ky=putkey(t,n);auto&ca=memo[n];auto it=ca.find(ky);if(it!=ca.end())return it->second;vis[n]++;bool yes=0;int mx=n-1;while(mx>=0&&!t.m[mx])--mx;vector<int>cand;int worst=999,p=-1;for(int h=t.m[mx];h;h&=h-1){int j=__builtin_ctz(h),ct=0;for(int m:byMust[must])if(m>>j&1&&pc(m&need)>=tot-8*(n-1))ct++;if(ct<worst)p=j,worst=ct;}if(worst){vector<pair<int,int>>rank;for(int m:byMust[must])if(m>>p&1&&pc(m&need)>=tot-8*(n-1)){int w=0;for(int j=0;j<n;j++)w+=(j+1)*(j+1)*pc(m&t.m[j]);rank.push_back({-w,m});}sort(rank.begin(),rank.end());for(auto[pr,m]:rank){State child;for(int i=0;i+1<n;i++)child.m[i]=(t.m[i]&~m)|(t.m[i+1]&m);if(solve(child,n-1)){yes=true;break;}}}if(!yes)miss[n]++;if(ca.size()>220000)ca.clear();ca.emplace(ky,yes);return yes;}
int main(int ac,char**av){assert(ac>=4);string root=av[1],pref=av[2];ifstream f(root+"/local.dat",ios::binary),q(root+"/local4.dat",ios::binary);int N[3],nf;read0(f,N,3);T D;read0(f,&D,1);vector<T>H[3];for(int l=0;l<3;l++){H[l].resize(N[l]);read0(f,H[l].data(),N[l]);f.seekg(8*N[l],ios::cur);}read0(q,&nf,1);vector<uint16_t>w(nf);read0(q,w.data(),nf);for(int m:w){assert(pc(m)<=8);for(int t=m;;t=(t-1)&m){byMust[t].push_back(m);if(!t)break;}}array<S,1050>slices{};read0(q,slices.data(),1050);
 for(int g=3;g<ac;g++){int c=atoi(av[g]);vector<S>sl(slices.begin(),slices.end());vector<int>o4(1050);for(int s=0;s<1050;s++)o4[s]=s;ofstream neg(root+"/reject4_"+to_string(c)+".bin",ios::binary);ifstream inp(root+"/"+pref+to_string(c)+".i32",ios::binary);assert(inp);ofstream out(root+"/"+(pref=="local"?"local4raw_":"local4_")+to_string(c)+".i32",ios::binary);int got=0,ok=0;for(int h;inp.read((char*)&h,4);){got++;int a=h/N[2],b=h%N[2];array<int,127>need;for(int i=0;i<127;i++){need[i]=max(0,D[i]-H[0][a][i]-H[1][c][i]-H[2][b][i]);assert(need[i]<=5);}bool bad=0;for(int s=0;s<1050;s++){State t{};for(int j=0;j<15;j++)for(int k=0;k<need[sl[s][j]];k++)t.m[k]|=1<<j;if(!solve(t,5)){bad=1;int wh=o4[s];neg.write((char*)&h,4);neg.write((char*)&wh,4);if(s>0){swap(sl[s],sl[s/3]);swap(o4[s],o4[s/3]);}break;}}if(!bad){ok++;out.write((char*)&h,4);}}cout<<"genuine 4D 15-point feasibility for each of 1050 sections center "<<c<<" from "<<got<<" to "<<ok<<" cumulative nodes";for(int i=1;i<=5;i++)cout<<" "<<vis[i];cout<<endl;}}

~~~~~~


<a id="item-8705706d1dd7"></a>

### astra_max_plane/seven19_fourfold_local.py

~~~~~~py
"""Exact local input for the last five unknown sheets on EVERY four-dimensional Boolean quotient of eight augmented labels. Unlike a fractional dual, the 4D oracle must find an actual integer five-row cover (or exhaust all of them)."""
from seven19_backbone_local import parts
from four15_real_templates import F
from pathlib import Path
import numpy as np,sys
r=Path(sys.argv[1]);full=sorted(q>>1 for q in F if q and not any(q!=v and (v&q)==q for v in F));print('all maximal 4D sheets',len(full),flush=True);sp=[]
for p in parts(5):sp.append([min((z:=sum(p[i]for i in range(4)if s>>i&1)),255^z)-1 for s in range(1,16)])
assert len(sp)==1050
with (r/'local4.dat').open('wb')as f:
 np.array([len(full)],dtype='<i4').tofile(f);np.array(full,dtype='<u2').tofile(f);np.asarray(sp,dtype=np.uint8).tofile(f)

~~~~~~


<a id="item-9f594263e62e"></a>

### astra_max_plane/seven19_fourteen_geometry.cpp

~~~~~~cpp
// All 1490 candidate true 7D unordered noncut normals/wedges after physical graph checks. No assumption of template symmetry; binary records 20 bytes. Calls program only on scratch output when needed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <vector>
#include <iostream>
#include <fstream>
using namespace std;using U=uint64_t;using V=array<int,8>;struct B{U a,b;};struct __attribute__((packed)) D{U lo,hi;uint16_t base;uint16_t flags;};static_assert(sizeof(D)==20);
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf,x,y,z,t;f>>n>>nf>>x>>y>>z>>t;vector<B>F(nf);for(auto &h:F)f>>h.a>>h.b;vector<array<int,2>>G{{0,1},{2,3},{4,5},{x,y},{z,t}};vector<vector<int>>parts;for(int j=0;j<15;j++){vector<int>p{0,1,2,3,4,5,6,7};int u=0;for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){if(j==5+u){int a=p[G[k][0]],b=p[G[k][1]];for(int&v:p)if(v==b)v=a;a=p[G[i][0]];b=p[G[i][1]];for(int&v:p)if(v==b)v=a;}u++;}if(j<5){int a=p[G[j][0]],b=p[G[j][1]];for(int&v:p)if(v==b)v=a;}parts.push_back(p);}
 long long nn=0;for(int j=0;j<n;j++){int sig,d;V a;f>>sig>>d;for(auto &v:a)f>>v;do{int g[128]{};B b{};for(int s=1;s<128;s++){g[s]=g[s&(s-1)]+a[__builtin_ctz(s)];if(g[s]==d){if(s<64)b.a|=1ULL<<s;else b.b|=1ULL<<(s-64);}}bool ok=true;for(auto h:F)if(!((h.a&b.a)||(h.b&b.b))){ok=false;break;}if(!ok)continue;int base=0;for(int s=1;s<16;s++){int m=(s&8)<<3;for(int k=0;k<3;k++)if(s>>k&1)m|=3<<(2*k);if(g[m]==d)base|=1<<s;}if(!base)continue;
 int fl=0;for(int j=0;j<15;j++){V p{};for(int i=0;i<8;i++)p[parts[j][i]]+=a[i];if(count(p.begin(),p.end(),d)==2&&count(p.begin(),p.end(),0)==6)fl|=1<<j;}D w{b.a,b.b,(uint16_t)base,(uint16_t)fl};o.write((char*)&w,sizeof(w));nn++;
 }while(next_permutation(a.begin(),a.end()));}cerr<<"7D/19 nonvanishing matching all orientations "<<nn<<endl;}

~~~~~~


<a id="item-685e4ea91d09"></a>

### astra_max_plane/seven19_fourteen_oracle.cpp

~~~~~~cpp
#include <array>
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <climits>
using namespace std;using U=uint64_t;struct __attribute__((packed)) D{U lo,hi;uint16_t base;uint16_t flags;};extern "C" void price(D*w,int n,int*pr,int*best,int*ix){int S[16][256]{},fs[32768]{};for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);S[i][m]=S[i][m&(m-1)]+(j?pr[j-1]:0);}for(int m=1;m<32768;m++)fs[m]=fs[m&(m-1)]+pr[127+__builtin_ctz(m)];fill(best,best+65536,INT_MIN);for(int i=0;i<n;i++){auto &v=w[i];U a=v.lo,b=v.hi;int z=S[0][a&255]+S[1][(a>>8)&255]+S[2][(a>>16)&255]+S[3][(a>>24)&255]+S[4][(a>>32)&255]+S[5][(a>>40)&255]+S[6][(a>>48)&255]+S[7][a>>56]+S[8][b&255]+S[9][(b>>8)&255]+S[10][(b>>16)&255]+S[11][(b>>24)&255]+S[12][(b>>32)&255]+S[13][(b>>40)&255]+S[14][(b>>48)&255]+S[15][b>>56]+fs[v.flags];auto k=v.base;if(z>best[k])best[k]=z,ix[k]=i;}}

~~~~~~


<a id="item-7c33e52538d9"></a>

### astra_max_plane/seven19_fourteen_price.py

~~~~~~py
"""Search positive integer joint capacities for each of the complete 4D/16 projected families with fixed candidate cut count; a fractional positive admits further integral branching and never counts as theorem. No expensive dense master matrix."""
from pathlib import Path
from itertools import combinations
import numpy as np,sys,ctypes,json,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from four15_real_templates import E
def run(ty,dr,template='T14',end=100000,offset=0):
 dr=Path(dr);oo=dr/f'{ty}-{template}-prices';oo.mkdir(exist_ok=True);L=np.load(dr/f'{template}.npy').astype(np.int32);P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K=ctypes.CDLL(str(dr/'price16.so'));K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p];A=np.memmap(dr/f'{ty}16.bin',mode='r',dtype=np.dtype([('mask','<u8',2),('base','<u2'),('flag','<u2')]));best=np.empty(65536,dtype='i');ix=best.copy();C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=int);d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in C0),[3]*5,[4]*10]
 pool=set();found=set();ys=sorted(oo.glob('y*.json'));seen=0;qcache=oo/'pool';known=oo/'relaxed';YES=set(json.loads(known.read_text())if known.exists()else[]);total=len(L)
 def sep(y):
  assert y.max()*142<1e9 and y.min()>=0;K.price(P(A),len(A),P(y),P(best),P(ix));pool.update(map(int,ix[best>=0]));return int(d@y)-best[L].astype(np.int64).sum(axis=1)
 def ori(Y):
  R=A[Y];x=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];sc=(R['flag'][:,None]>>np.arange(15))&1;return np.c_[x,sc]
 cache=dr/f'{ty}-{template}-assignprice.npz';unchosen=np.arange(len(L),dtype=np.int32);paid=0
 if cache.exists():
  Z=np.load(cache);iv=np.zeros(65536,dtype=np.int32);iv[Z['r']]=np.arange(len(Z['r']));li=iv[L];oldw=Z['w'];mt=Z['m'];rt=Z['t'];assert len(oldw)<=len(ys)
  for j in range(len(oldw)):
   y=np.array(json.loads(ys[j].read_text()),dtype='i');assert np.array_equal(y,oldw[j]);unchosen=unchosen[rt[j]<=mt[j,li[unchosen]].sum(axis=1)]
  paid=len(oldw);found=set(range(len(L)))-set(unchosen)
 for f in ys[paid:]:found|=set(np.flatnonzero(sep(np.array(json.loads(f.read_text()),dtype='i'))>0))
 if qcache.exists():pool.update(json.loads(qcache.read_text()))
 if template!='T14' and not ys:
  for g in [ty]:
   for fd in sorted((dr/f'{g}-T14-prices').glob('y*.json')):
    y=np.array(json.loads(fd.read_text()),dtype='i');gg=sep(y);add=set(map(int,np.flatnonzero(gg>0)))-found
    if add:
     f2=oo/f'y{len(ys):05d}.json';f2.write_text(fd.read_text());ys.append(f2);found|=add
 sep(np.ones(len(d),dtype='i'));base=len(found);print('catalog',ty,len(A),'tested',len(ys),'already strict',len(found),'of',total,'old relaxed',len(YES),flush=True)
 start=time.monotonic()
 for t in range(offset,min(end,total)):
  if t in found or t in YES:continue
  F,qt=np.unique(L[t],return_counts=True);look={h:i for i,h in enumerate(F)}
  for it in range(225):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];G=np.array([look[h]for h in A['base'][ids]],dtype=int)
   if len(set(G))<len(qt):
    print('impossible missing role',t,flush=True);found.add(t);break
   X=ori(ids);n=len(ids);E0=np.c_[(G[:,None]==np.arange(len(qt))).T,np.zeros(len(qt))];A0=np.c_[-X.T,-np.ones(len(d))];ss=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(A0),b_ub=-d,A_eq=csc_matrix(E0),b_eq=qt,bounds=(0,None),method='highs',options={'presolve':True})
   if not ss.success:print('failure',t,ss.status,flush=True);break
   if ss.fun<1.e-8:YES.add(t);break
   y=np.rint(-ss.ineqlin.marginals*2e6).clip(0,None).astype('i');gap=sep(y);new=set(map(int,np.flatnonzero(gap>0)))-found
   if new:
    fd=oo/f'y{len(ys):05d}.json';fd.write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(fd);found|=new
    print('price',t,it,'cert',len(found),'new',len(new),'left',total-len(found),'min gap',gap[list(new)].min(),'time',round(time.monotonic()-start,1),flush=True)
   if t in found:break
  seen+=1
  if seen%8==0:known.write_text(json.dumps(sorted(map(int,YES))));qcache.write_text(json.dumps(sorted(map(int,pool))))
 known.write_text(json.dumps(sorted(map(int,YES))));qcache.write_text(json.dumps(sorted(map(int,pool))));print('summary',ty,template,'certified',len(found),'relaxyes',len(YES),'of',total,flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3]if len(sys.argv)>3 else'T14',int(sys.argv[4])if len(sys.argv)>4 else 100000,int(sys.argv[5])if len(sys.argv)>5 else 0)

~~~~~~


<a id="item-4a0bf77767a5"></a>

### astra_max_plane/seven19_fourteen_surcharge.cpp

~~~~~~cpp
#include <array>
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <climits>
using namespace std;using U=uint64_t;struct __attribute__((packed)) D{U lo,hi;uint16_t base;uint16_t flags;};extern "C" void price(D*w,int n,int*pr,int*best,int*ix,int *pen){int S[16][256]{},fs[32768]{};for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);S[i][m]=S[i][m&(m-1)]+(j?pr[j-1]:0);}for(int m=1;m<32768;m++)fs[m]=fs[m&(m-1)]+pr[127+__builtin_ctz(m)];fill(best,best+65536,INT_MIN);for(int i=0;i<n;i++){auto &v=w[i];U a=v.lo,b=v.hi;int z=S[0][a&255]+S[1][(a>>8)&255]+S[2][(a>>16)&255]+S[3][(a>>24)&255]+S[4][(a>>32)&255]+S[5][(a>>40)&255]+S[6][(a>>48)&255]+S[7][a>>56]+S[8][b&255]+S[9][(b>>8)&255]+S[10][(b>>16)&255]+S[11][(b>>24)&255]+S[12][(b>>32)&255]+S[13][(b>>40)&255]+S[14][(b>>48)&255]+S[15][b>>56]+fs[v.flags];if(v.flags&31)z-=pen[i];auto k=v.base;if(z>best[k])best[k]=z,ix[k]=i;}}

~~~~~~


<a id="item-d0eee0de36d9"></a>

### astra_max_plane/seven19_fourteen_templates.py

~~~~~~py
"""Expand the exactly enumerated 14-true-cut four-dimensional 16-plane graph class, and retrieve every possible pair of original noncut traces by sevenfold row intersections. Coordinates are 5 distinct block labels; no noncut maximalization is assumed."""
from four15_real_templates import E,V,C,F
import numpy as np,itertools,sys
from pathlib import Path
from collections import Counter
def allq(cat):
 O=[h for h in F if h and h.bit_count()<8];vv=np.array(V);I=np.array([[(h>>s)&1 for s in V]for h in O],dtype=np.uint8);I2=I[:,None,:]+I[None,:,:];pc=list(itertools.permutations(range(5)));perm=[]
 for p in pc:
  ip=[min((x:=sum(1<<p[i]for i in range(5)if s>>i&1)),31^x)for s in range(16)]
  perm.append({h:sum(1<<ip[s]for s in V if h>>s&1)for h in F})
 fixed=Counter([C[E.index((0,1))],C[E.index((1,2))]]);ans=set();graph=set();total=0;his=[];cc=0
 for row in Path(cat).read_text().splitlines():
  c,g,orb,ok,*other=map(int,row.split())
  if c!=14 or not ok:continue
  cc+=1;gg=[h for j,h in enumerate(C)for n in range((g>>(2*j))&3)];nn=np.array([max(0,7-sum((h>>s)&1 for h in gg))for s in V]);A,B=np.nonzero(np.all(I2>=nn,axis=2));AB=[(O[a],O[b])for a,b in zip(A,B)if a<=b];assert AB;total+=orb*len(AB);his.append((orb,len(AB)))
  for p in perm:
   w=Counter(p[s]for s in gg)
   if any(w[s]<n for s,n in fixed.items()):continue
   w.subtract(fixed);u=tuple(sorted(s for s,n in w.items()for j in range(n)));assert len(u)==12;graph.add(u)
   for a,b in AB:ans.add(u+tuple(sorted((p[a],p[b]))))
 assert cc==13;print('all 14-cut graphs',sum(z for z,c in his),'labelled complete covers',total,'fixed two edge templates',len(ans),'cut multisets',len(graph),'hist',his,flush=True);return sorted(ans)
if __name__=='__main__':
 U=allq(sys.argv[1]);np.save(sys.argv[2],np.array(U,dtype=np.uint16))

~~~~~~


<a id="item-7880a3838571"></a>

### astra_max_plane/seven19_full_axis_micro.py

~~~~~~py
"""Exact relaxation of seven residual original sheets conditional on known 6-cut responders. Include all genuine high-cardinality original maximal directions, every exact physical one/two-fold responder (even nonmaximal), and bound omitted small-cardinality rows by per-layer independent incidence; no spectral assumptions from five-cut proofs. Strict integer prices certified on ALL of this safe envelope."""
from pathlib import Path
import sys,numpy as np,json,os
from functools import lru_cache
from itertools import permutations
from seven19_joint_twofold_original import physical,Sep,groups
import seven19_joint_twofold_original as oracle
from seven19_layers import signatures
from seven19_twofold_sources import CUT,E,cut
@lru_cache(None)
def high(nn):
 out=set()
 for s,rr in signatures().items():
  if sum(s)<nn:continue
  for d,*a in rr:
   for b in set(permutations(a)):
    v=[0]
    for x in b[:7]:v +=[t+x for t in v]
    out.add(sum(1<<i for i,u in enumerate(v)if u==d))
 return out
@lru_cache(None)
def low(nn):
 a=np.array([v for v in signatures()if sum(v)<nn],dtype='i4');return np.array([c for c in a if not np.any(np.all(a>=c,axis=1)&np.any(a>c,axis=1))],dtype='i4')
def go(root,k,output,nn):
 root=Path(root);out=Path(output);out.mkdir(exist_ok=True,parents=True);K=int(k);n=int(nn);Hpool=high(n);oracle.shapes=lambda:low(n)
 print('all real high-cardinality 7D physical masks',len(Hpool),'omitted smaller-cardinality dominated profiles',len(low(n)),flush=True)
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  g=int(d.name.split('-')[0]);lines=(d/'input').read_text().splitlines();N=int(lines[0].split()[2]);H=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+N]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');a=np.fromfile(d/'x.key','<i4').reshape(-1,K)
  for i in ids:
   s=out/f'{g}-{i}.json'
   if s.exists():continue
   extra=[H[j]for j in a[i]];X,D,L,b=physical(g,extra,pool=Hpool);m=Sep(X,D,L);v,st=m.run(X,D,L);s.write_text(json.dumps(dict(g=g,i=int(i),n=n,nn=len(X),steps=st,proof=v),separators=(',',':')));print(g,i,len(X),st,('GAP '+str(v[-1])if v is not None else'OPEN'),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-5367e0cffddc"></a>

### astra_max_plane/seven19_general_graded.py

~~~~~~py
"""Bundle or check a fixed cut graph via a small number of increasingly precise labelled-orbit relaxations. Original frequency IDs, the actual graph, and every piece of integer proof must agree. Each negative is counted ONCE, never inferred from pass or exit status."""
from pathlib import Path
import gzip,json,sys,tempfile,os,subprocess
from seven19_fast_cert_audit import get,run
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def arc(g):return C/f'seven19_p5_g{g}_stages.json.gz'
def verify(g,files):
 J=json.load(gzip.open(arc(g),'rt'));assert J['graph']==g;cov=set();P0=None;rs=J['records'];assert len(rs)==len(files)
 with tempfile.TemporaryDirectory()as temp:
  for n,((ids,flags,trees),f)in enumerate(zip(rs,files)):
   D=get(f);assert D['graph']==g
   if n==0:P0=D['profiles'];assert ids==list(range(6414))
   assert D['profiles']==[P0[i]for i in ids];k0=set(map(int,trees));cur={ids[k]for k in k0};assert not cov&cur;cov|=cur;q=Path(temp)/f't{n}.gz'
   with gzip.open(q,'wt')as h:json.dump(trees,h,separators=(',',':'))
   run(f,q,set(range(len(ids)))-k0)
 assert cov==set(range(6414));print('PASS',g,'6414 ORIGINAL spectra; complete verified integer disjunction',flush=True)
def archive(g,config):
 A=json.load(open(config));cov=set();R=[];ff=[]
 for dr,j,ip,flags,dirs in A:
  dr=Path(dr);f=dr/j;ff.append(f);ids=list(range(6414))if ip=='-'else json.loads((dr/ip).read_text());D=get(f);assert D['graph']==g and len(ids)==len(D['profiles']);T={}
  for k,old in enumerate(ids):
   if old in cov:continue
   for ds in dirs:
    q=dr/ds/f'case{k:04d}.json'
    if not q.exists():continue
    a=json.loads(q.read_text())
    if a['st']=='NO':T[k]=a['tree'];cov.add(old);break
  R.append((ids,flags,T))
 print('PROFILES BY GRADE',[len(z[2])for z in R], 'UNCLOSED',sorted(set(range(6414))-cov),flush=True)
 if len(cov)!=6414:return False
 with gzip.open(arc(g),'wt',compresslevel=8)as q:json.dump(dict(graph=g,records=R),q,separators=(',',':'))
 verify(g,ff);return True
def regenerate(g,dest,tab,spec,env):
 cmd0=dict(env);J=json.load(gzip.open(arc(g),'rt'));L=Path(spec).read_text().splitlines();fs=[]
 for k,(ids,flags,_) in enumerate(J['records']):
  dd=Path(dest);f=dd/(f'g{g}.json'if k==0 else f'g{g}-s{k}.json');fs.append(f);t=Path(spec)if k==0 else dd/f'g{g}-s{k}.spectra'
  if k:t.write_text(''.join(L[u]+'\n'for u in ids))
  ee={**cmd0,**flags,'SEVEN_PACKED_ONLY':'1'}
  if not f.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,t,f],env=ee,check=True)
 verify(g,fs)
if __name__=='__main__':archive(int(sys.argv[2]),sys.argv[3])if sys.argv[1]=='--pack'else verify(int(sys.argv[1]),sys.argv[2:])

~~~~~~


<a id="item-4eb552e1d893"></a>

### astra_max_plane/seven19_girth_replay.py

~~~~~~py
"""Cold exact proof for selected high-girth candidate graphs. Requirements: numpy, scipy.sparse (not LP-solving), C++. Only pre-existing substantive 6D lemma: every 18-sheet 7-cover has triangle-free maximal true-cut graph. The actual labels of six-dimensional solutions are not assumed."""
from pathlib import Path
import os
for k in ['SEVEN_WEAK_SIX','SEVEN_NO_FOLD','SEVEN_TRANSFER_G','SEVEN_TRIANGLE_ONLY']:os.environ[k]='1'
import numpy as np,json,gzip,sys,subprocess
from itertools import combinations
from scipy.sparse import vstack
from seven19_warm_bounds import load
P=Path(__file__).resolve().parent;cert=P/'certificate_examples'/os.environ.get('SEVEN_CERT_FOLDER','seven_19_girth');dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);E=list(combinations(range(8),2))
def store(g,low,pf,wf,mode="simple",exception=None):
 cert.mkdir(exist_ok=True);L=np.loadtxt(low,dtype=np.int64).tolist();A=json.loads(Path(pf).read_text());W=json.loads(Path(wf).read_text());assert W['st']=='NO';v=dict(g=g,low=L,prices=A['weights'],post=W,mode=mode,girth=A.get('girth',False))
 if exception is not None:v['lowcase']=json.loads(Path(exception).read_text())
 with gzip.open(cert/f'g{g}.json.gz','wt')as f:json.dump(v,f,separators=(',',':'))
def main(w,selt):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True)
 def exe(f):
  out=w/f
  if not out.exists() or out.stat().st_mtime < (P/(f+'.cpp')).stat().st_mtime:subprocess.run(['c++','-O3','-std=c++17',P/(f+'.cpp'),'-o',out],check=True)
  return out
 cf=P/'seven_augmented_orbits.tsv';subprocess.run([exe('seven19_cramer_catalog'),cf],check=True);tab=w/'cols';catalog=exe('seven_priced_columns')
 if not tab.exists():
  with tab.open('wb')as h:subprocess.run([catalog,'write',cf,'1524'],stdout=h,check=True)
 cs=exe('seven19_price_server');low=exe('seven_low_singleton');proc=subprocess.Popen([cs,tab],stdin=-1,stdout=-1,text=True);C=np.memmap(tab,mode='r',dtype=dt)
 def cmd(q):proc.stdin.write(q+'\n');proc.stdin.flush();return np.fromstring(proc.stdout.readline(),dtype=np.int64,sep=' ')
 for fn in sorted(cert.glob('*.json.gz')):
  with gzip.open(fn,'rt')as f:J=json.load(f)
  g=J['g'];t=19-g.bit_count()
  if selt and g not in selt:continue
  lf=w/f'g{g}.low';np.savetxt(lf,np.array(J['low']),fmt='%d');z=subprocess.run([low,cf,'1524',str(g),lf],capture_output=True,text=True,check=True);tail=int(z.stderr.split()[-1]);assert z.stderr.split()[-2]=='left';raw=[tuple(map(int,l.split()))for l in z.stdout.splitlines()if l.strip()];assert len(raw)==tail
  ec=[e for j,e in enumerate(E)if g>>j&1];r=np.array([max(0,7-sum(((s>>i)^(s>>j))&1 for i,j in ec))for s in range(1,128)]);lb,n=cmd(f'G {g} 7 19')
  from seven19_graph_transfer import forbidden_fold
  fs=forbidden_fold(g)if J.get('girth') or raw else []
  if raw:
   LL=J.get('lowcase',[]);assert sorted(tuple(i['v'])for i in LL)==sorted(raw);native=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);idx0=np.flatnonzero(C['cost']==5040);assert len(idx0)==1688;VV=C[idx0]['v'];Cu=native@VV[:,1:].T==VV[:,0];masks=[sum(1<<s for s,x in enumerate(row,1)if x)for row in Cu.T];inds=np.array([i for i,m in enumerate(masks)if all(m&v for v in fs)]);X0=Cu[:,inds]
   for rec in LL:
    d,*a=rec['v'];h=native@a==d;mask=sum(1<<s for s,x in enumerate(h,1)if x)
    if 'fold'in rec:ff=int(rec['fold']);assert ff in fs and not mask&ff;continue
    d0=np.maximum(r-h,0);X=X0;bad=False
    for y in rec['y']:
     w=np.array(y,dtype=np.int64);assert min(w)>=0 and w.sum()<2**30;val=w@X;M=int(max(val));S=w@d0
     if S>(t-1)*M:bad=True;break
     X=X[:,val>=S-(t-2)*M]
    assert bad
  if J.get('girth'):n=int(cmd('F '+str(len(fs))+' '+' '.join(str(i) for v in fs for i in(v&((1<<64)-1),v>>64)))[0])
  for y in J['prices']:
   M,D,n=cmd('D 0 '+' '.join(map(str,y)));assert min(y)>=0 and D==int(r@np.array(y)) and n>0
  ii=cmd('I');assert ii[0]==len(ii)-1==n;idx=ii[1:];A=np.ascontiguousarray(C[idx]['h']).view(np.uint8).reshape(n,16);pf=w/f'g{g}.npz';np.savez_compressed(pf,v=C[idx]['v'],bits=A,weights=np.array(J['prices'],dtype=np.int64),remainder=t,req=r,complete=True)
  mode=J.get('mode','simple')
  os.environ.pop('SEVEN_NEW_QUOTIENT',None)
  if mode=='quotient':os.environ['SEVEN_NEW_QUOTIENT']='1'
  if mode in ('nonunit','quotient'):
   lim=w/'projected6'
   if not lim.exists():
    with lim.open('w')as fp:subprocess.run([exe('seven_projected_charge'),cf,P.parent/'astra_cube6/small/classes.txt'],stdout=fp,check=True)
   os.environ['SEVEN_CHARGE_PATH']=str(lim);os.environ.pop('SEVEN_WEAK_SIX',None)
   import seven19_warm_bounds as ww
   from seven_pack_sat import charges
   ww.charges=charges
  else:os.environ['SEVEN_WEAK_SIX']='1'
  G,t,N,U,F,b0,B,b1,orbits=load(pf);A=vstack([F,B],format='csr');b=np.r_[b0,b1];L=J['post'];assert G==g and list(N)==L['ids'];proven=False
  for sparse in L['proof']:
   y=np.zeros(len(b),dtype=np.int64);assert len({j for j,m in sparse})==len(sparse)
   for j,z in sparse:assert 0<=j<len(b)and z>=0;y[j]=z
   # Certificates generated with floating hints are checked by exact integer linear combinations and bounded slot knapsacks. Explicit bound protects int64.
   assert sum(map(int,y))*(t+1)<2**62;support=np.flatnonzero(y);v=-np.asarray(A[support].T@y[support]).ravel();hb=int(y@b);o=np.argsort(-v);take=o[np.cumsum(U[o])-U[o]<t];vals=np.repeat(v[take],U[take])[:t];pre=np.r_[0,np.cumsum(vals)]
   if len(vals)<t or hb+pre[t]<0:proven=True;break
   for l in range(1,t+1):U[(U>=l)&(hb+l*v+pre[t-l]<0)]=l-1
   for po in orbits:
    if len(po)>1:U[list(po)]=min(U[i]for i in po)
   if sum(U)<t or np.any((-A.minimum(0))@U < -b):proven=True;break
  assert proven,('bad terminal',g);print('verified',g,'cuts',19-t,'tail candidates 0, high remaining',n,'terminal slots',len(N),'integer prices',len(L['proof']),flush=True)
 proc.terminate()
if __name__=='__main__':
 if sys.argv[1]=='store':store(int(sys.argv[2]),*sys.argv[3:])
 else:main(sys.argv[1],set(map(int,sys.argv[2:])))

~~~~~~


<a id="item-90e2383a0a69"></a>

### astra_max_plane/seven19_graph4_collect.py

~~~~~~py
"""Exact necessary integer coordinates of a four-cut graph's noncut columns. Actual full cuts after each 1,2,3,4 forest merge are counted; signed coverage is compressed to orbits only by addition, never assuming invariance of an actual solution."""
from pathlib import Path
from functools import cache
from collections import Counter
from itertools import permutations,combinations
import numpy as np,sys,json,os
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven_pack_sat import charges,Q as charge_table
from math import gcd
F=list(combinations(range(8),2));allx=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16)
def columns(g,Table,pr,out):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(Table).read_text().splitlines()];J=[(list(map(int,a.split())),[tuple(map(int,h.split(':')))for h in b.split()])for a,b in (l.split('|')for l in Path(pr).read_text().splitlines())];ids=sorted({i for _,l in J for i,n in l});E=[F[j]for j in range(28)if g>>j&1];marked=tuple(map(int,os.environ.get('SEVEN_MARKED_LABELS','')));orbit=[p for p in permutations(range(8))if all(p[j]==j for j in marked)and {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];lv=lambda s:min(s.bit_count(),8-s.bit_count());ptset=set(range(1,128));PO=[]
 while ptset:
  s=min(ptset);b=sorted({min(v:=sum(1<<p[i]for i in range(8)if s>>i&1),255^v)for p in orbit});ptset-=set(b);PO.append(b)
 D=np.array([7-sum(((s>>i)^(s>>j))&1 for i,j in E)for s in range(1,128)]);d=[sum(D[s-1]for s in b)for b in PO];C=np.array([np.isin(range(1,128),b)for b in PO],dtype=np.int16).T;subset=[t for z in range(1,len(E)+1)for t in combinations(E,z)];subs=set(subset);CO=[]
 while subs:
  s=min(subs,key=lambda a:(len(a),a));o=sorted({tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in orbit});subs-=set(o);CO.append([subset.index(t)for t in o])
 # Restrict labelings to sorted equal-neighbour twin blocks, a subgroup of graph automorphisms preserving all features; not an invariant solution assumption.
 def twin(i,j):return {tuple(sorted((j if a==i else i if a==j else a,j if b==i else i if b==j else b)))for a,b in E}==set(E)
 tw=[(i,j)for i,j in combinations(range(8),2)if i not in marked and j not in marked and twin(i,j)];Q=[];target_per=[]
 for s in subset:
  groups=[{i}for i in range(8)]
  for i,j in s:
   a=next(u for u in groups if i in u);b=next(u for u in groups if j in u);
   if a is not b:groups.remove(a);groups.remove(b);groups.append(a|b)
  Q.append(np.array([[i in b for b in groups]for i in range(8)],dtype=np.int16));dim=len(groups)-1;z=sum(any(i in b and j in b for b in groups)for i,j in E);mm=19-z
  if dim==6:cc=int(os.environ.get('SEVEN_SIX_TRUE_CUTS',6));assert mm==18
  elif dim==5:cc=7 if os.environ.get('SEVEN_NO_SIXCUT_LIFT') else 6;assert mm==17
  elif dim==4:cc=max(0,55-3*mm)
  elif dim==3:cc=max(0,50-3*mm)
  elif dim==2:cc=max(0,21-mm)
  else:raise ValueError('not a four- or five-cut graph')
  if os.environ.get('SEVEN_MATCH_PERSIST') and len({i for e in s for i in e})==2*len(s):cc=max(cc,len(E)-len(s)+len(s)*max(0,8-len(E)))
  target_per.append(max(0,cc-(len(E)-z)))
 # Lower bounds for additional true cuts, per restriction (remaining original cuts may be repeated, which is harmless).
 d+=[sum(target_per[j]for j in co)for co in CO];C6=[c for c in CO if len(subset[c[0]])==1];d+= [-2*len(c)for c in C6];L=[lv(b[0])-1 for b in PO]
 forb=forbidden_fold(g);qb=np.array([[(v>>i)&1 for v in forb]for i in range(1,128)],dtype=np.int16);O={};meta={}
 extra=None
 if os.environ.get('SEVEN_MORE_SIX_GRAPH'):
  from seven19_sixgraph_features import SixFeatures
  extra=SixFeatures(E,orbit);d+=extra.rhs.tolist()
 more=None
 if os.environ.get('SEVEN_FULL_DIAGONALS'):
  from seven19_allfold_features import FoldFeatures
  more=FoldFeatures(E,orbit);d+=more.rhs.tolist()
 double=None
 if os.environ.get('SEVEN_DOUBLE_GRAPH'):
  from seven19_double_cut_features import DoubleFeatures
  double=DoubleFeatures(E,orbit);d+=double.rhs.tolist()
 strong5=bool(os.environ.get('SEVEN_SEVERE_PAIR'));CN=[c for c in CO if len(subset[c[0]])==2]
 if strong5:
  from five17_multiresource import val as severe5val
  d+=[len(c)*((10 if os.environ.get('SEVEN_NO_SIXCUT_LIFT') else 9)-2*(len(E)-2)) for c in CN]
 # Every feature is a sum on graph-stabilizer orbits; so actual single columns can be represented by their canonical orientation. This does NOT require a multiset of columns to be invariant. The regular digit-word action depends only on multiplicities; cache it independently of the coefficient values.
 legacy=bool(os.environ.get('SEVEN_LEGACY_PERMS'))
 @cache
 def words(mult):
  seq=tuple(i for i,n in enumerate(mult)for _ in range(n));u=np.array(sorted(set(permutations(seq))),dtype=np.int8)
  if not legacy:
   d0=9**np.arange(7,-1,-1,dtype=np.int64);code=u@d0
   # Lex-minimal label sequence in each actual orbit; test all automorphisms, but only against as-yet-minimal rows.
   for perm in orbit:
    if tuple(perm)==tuple(range(8)):continue
    keep=code<=u[:,perm]@d0;u=u[keep];code=code[keep]
  else:
   mask=np.ones(len(u),dtype=bool)
   for l,r in tw:mask&=u[:,l]<=u[:,r]
   u=u[mask]
  return u
 @cache
 def charge_lut(d,sortedrow):
  if not sortedrow:return
  types=tuple(sorted(set(sortedrow)));t=len(types);lo=min(types);z=np.zeros((max(types)-lo+1,)*2,dtype=np.int8)
  for k,x in enumerate(types):
   for y in types[k:]:
    r=list(sortedrow);r.remove(x)
    if y not in r:continue
    r.remove(y);r.append(x+y);b0=(int(d),)+tuple(sorted(r));gg=gcd(*b0);z[x-lo,y-lo]=z[y-lo,x-lo]=charge_table[tuple(b//gg for b in b0)]
  return lo,z
 def pack(row,j,keep=False):
  d=row[0,0] if len(row)else 0;a=row[:,1:];inc=(allx@a.T==d).T.astype(np.int16);v=inc@C;ok=np.all(inc@qb>0,axis=1);Cfs=[]
  S5=[None]*len(Q)
  for jj,(b,ff) in enumerate(zip(Q,subset)):
   z=a@b;zs=np.sort(z,axis=1);Cfs.append(np.all(zs[:,:-2]==0,axis=1)&np.all(zs[:,-2:]==d,axis=1))
   if len(ff)==2:
    if strong5:
     if legacy:S5[jj]=np.fromiter((severe5val(int(d),tuple(map(int,s)))for s in zs),dtype=np.int16)
     else:
      uq,back=np.unique(zs,axis=0,return_inverse=True);S5[jj]=np.array([severe5val(int(d),tuple(map(int,q)))for q in uq],dtype=np.int16)[back]
    mask=np.array([[(v>>i)&1 for i in range(6)]for v in range(1,64)],dtype=np.int16);ok&=np.any(mask@z.T==d,axis=0)
  CS=np.array(Cfs).T;R6=np.stack([CS[:,c].sum(axis=1) for c in CO],axis=1)
  if legacy:Z=np.array([charges(tuple(r),E)for r in row],dtype=np.int8)
  else:
   lo,tab0=charge_lut(int(d),tuple(sorted(map(int,a[0]))));Z=np.stack([tab0[a[:,u]-lo,a[:,v]-lo]for u,v in E],axis=1)
  ok&=np.max(Z,axis=1)<2
  Z0=np.stack([-(Z[:,c]>0).sum(axis=1)for c in C6],axis=1)
  vv=np.c_[v,R6,Z0] if extra is None else np.c_[v,R6,Z0,extra.features(inc)]
  if more is not None:vv=np.c_[vv,more.features(inc)]
  if double is not None:vv=np.c_[vv,double.features(a,int(d))]
  if strong5:vv=np.c_[vv,np.stack([sum(S5[j]for j in c)for c in CN],axis=1)]
  return vv[ok],row[ok],inc[ok],CS[ok],Z[ok]
 PP=[(list(map(int,e)),[(i,n)for i,n in l])for e,l in J];dest=Path(out);tmp=dest.with_suffix(".part-geometry");j0=dict(graph=g,autos=len(orbit),layers=L,point_groups=PO,fold_groups=CO,edges=E,target=list(map(int,d)),profiles=PP);nr=0;bb=0
 sourceprice=os.environ.get('SEVEN_GROUP_PRICE');calcW=None
 if sourceprice:
  pricejson=json.load(open(sourceprice));assert int(pricejson['graph'])==g;calcW=np.array(pricejson['weights'],dtype=np.int32);calcLo={int(i):np.array(v,dtype=np.int32) for i,v in pricejson['bounds'].items()};assert calcW.min()>=0 and calcW.max()*127<2**30
 record=bool(os.environ.get('SEVEN_FIBER_ORIENTATIONS'));binonly=bool(os.environ.get('SEVEN_PACKED_ONLY'));mrec={};offsets={};wbin=None
 if binonly:wbin=dest.with_suffix('.partial-native').open('wb')
 # Write one signature at a time. Sorting native signed-int vectors gives exactly the old canonical option IDs, but no 100k Python tuples are kept in RAM.
 with tmp.open('w')as fp:
  if not binonly:fp.write(json.dumps(j0,separators=(',',':'))[:-1]+',"options":{')
  sep=''
  for i in ids:
   ss=set();hh={}
   for d0,*a in H[I[i]]:
    cnt=Counter(a);vals=sorted(cnt);z=np.array(vals,dtype=np.int16)[words(tuple(cnt[i]for i in vals))]
    for lo in range(0,len(z),1000):
     row=np.c_[np.full(min(1000,len(z)-lo),d0,dtype=np.int16),z[lo:lo+1000]]
     if calcW is not None:
      h0=(row[:,1:]@allx.T==d0).astype(np.int32);row=row[np.all(h0@calcW.T>=calcLo[i],axis=1)]
      if not len(row):continue
     val,raw,hit,_,_=pack(row,i)
     if len(val):
      assert val.min()>=-127 and val.max()<=127
      aa=np.ascontiguousarray(val,dtype='int8');ss.update(a0.tobytes() for a0 in aa)
      if record:
       for ao,rr,mask in zip(aa,raw,np.packbits(hit,axis=1,bitorder='little')):
        hh.setdefault(ao.tobytes(),set()).add(tuple(map(int,rr)))
   if ss:
    b=np.frombuffer(b''.join(ss),dtype='int8').reshape(-1,len(d));order=np.lexsort(b.T[::-1]);opts=b[order]
   else:opts=[]
   if record:mrec[str(i)]=[sorted(hh[oo.tobytes()])for oo in opts]
   if binonly:
    offsets[str(i)]=[nr,nr+len(opts)]
    if len(opts):opts.tofile(wbin)
   else:
    fp.write(sep+'"'+str(i)+'":');json.dump(opts.tolist()if len(opts)else[],fp,separators=(',',':'));sep=','
   nr+=len(opts)
   if i==1128:bb=len(opts)
  if not binonly:fp.write('}}')
  else:fp.write('{"format":"use packed row atlas"}')
 if binonly:
  wbin.close();os.replace(wbin.name,dest.with_suffix('.i8'));j0['offs']=offsets;dest.with_suffix('.packed').write_text(json.dumps(j0,separators=(',',':')))
 if record:
  import gzip
  with gzip.open(dest.with_suffix('.fiber.gz'),'wt')as ff:json.dump({'autos':orbit,'source':mrec},ff,separators=(',',':'))
 os.replace(tmp,dest);print(g,'auto',len(orbit),'native orbit count',len(PO),'coord',len(d),'summed options',nr,'B',bb,flush=True)
if __name__=='__main__':columns(int(sys.argv[1]),*sys.argv[2:])

~~~~~~


<a id="item-515a8be686cc"></a>

### astra_max_plane/seven19_graph_transfer.py

~~~~~~py
"""All maximizations of each folded 6D optimum must land in the verified 103-graph envelope. Positive and negative intersection demands are collective capacities, not 'different optima must be identical'."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
import numpy as np,os
P=Path(__file__).parent;F=list(combinations(range(7),2));E=list(combinations(range(8),2))
@cache
def small():
 fp=P.parent/'astra_cube6/robust11/three_patterns/small_pair_table/lift7_support/seven18_source_graphs.tsv';S=[int(l.split()[1])for l in fp.read_text().splitlines()];orig=np.array([[s>>j&1 for j in range(21)] for s in S],dtype=np.int32);perm=np.array([[1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in permutations(range(7))]);return np.unique((orig@perm.T).ravel())
def transfer(g):
 ed=[E[i]for i in range(28)if g>>i&1];L=[];G=None if os.environ.get('SEVEN_TRIANGLE_ONLY') else small()
 for e in ed:
  i,j=e;other=[u for u in range(8)if u not in e];mapping=[(other.index(u)if u in other else 6)for u in range(8)];new=[tuple(sorted((mapping[a],mapping[b])))for a,b in ed if (a,b)!=e]
  if len(set(new))<len(new):return []
  fixed=sum(1<<F.index(a)for a in new)
  if G is None:
   tri=[sum(1<<F.index(q)for q in combinations(z,2))for z in combinations(range(7),3)];
   if any(fixed&u==u for u in tri):return []
   poss=[0]
   for j in range(21):
    if fixed>>j&1:continue
    poss+= [a|1<<j for a in poss if not any((fixed|a|1<<j)&u==u for u in tri)]
   ok=np.array(sorted(poss),dtype=np.int32)
  else:ok=G[(G&fixed)==fixed]^fixed
  if not len(ok):return []
  L.append((e,other,int(fixed),ok))
 return L
if __name__=='__main__':
 import sys
 Z=[];C={};large=[]
 for l in Path(sys.argv[1]).read_text().splitlines():
  g,p,tr=map(int,l.split());V=transfer(g)
  if V:Z.append(l);C[p]=C.get(p,0)+1
  if p>=9:large.append((g,p,[len(z[-1])for z in V]))
 print('source labeled',len(small()),'survive',C,'top',large);Path(sys.argv[2]).write_text('\n'.join(Z)+'\n')
def graph_capacity(g,V,t):
 # V contains 7D augmented numerators incl denominator, n rows. Each S6 restriction Q_H is actual 63-hit vector written on the six unmerged labels.
 A=np.asarray(V,dtype=np.int32);n=len(A);discard=np.zeros(n,dtype=bool);R={};xs=np.array([[(s>>i)&1 for i in range(6)]for s in range(1,64)],dtype=np.int32);cutm=[sum(1<<s for s in range(1,64)if ((s>>i)^(s>>j))&1)for i,j in F]
 for (e,other,fix,targets)in transfer(g):
  H=xs@A[:,np.array(other)+1].T==A[:,0];raw=np.packbits(np.vstack([np.zeros((1,n),dtype=bool),H]),axis=0,bitorder='little').T.copy().view(np.uint64).ravel();discard|=raw==0;C=np.zeros(n,dtype=np.int32)
  for i,b in enumerate(cutm):C|=(((raw&~np.uint64(b))==0).astype(np.int32)<<i)
  union=int(np.bitwise_or.reduce(targets));discard|=(C&~union)!=0
  I=[i for i in range(21)if union>>i&1]
  if len(I)<=11:qs={sum(1<<i for i in s)for q in range(1,len(I)+1)for s in combinations(I,q)}
  else:qs={sum(1<<i for i in s)^c for q in range(0,4)for s in combinations(I,q)for c in(0,union)}-{0}
  tt=targets.tolist()
  for Q in sorted(qs):
   ub=max((m&Q).bit_count()for m in tt)
   if ub>=t:continue
   v=(C&Q)!=0
   if not np.any(v):continue
   key=np.packbits(v,bitorder='little').tobytes();R[key]=min(R.get(key,t),ub)
 return discard,[np.unpackbits(np.frombuffer(v,dtype=np.uint8),bitorder='little')[:n].astype(bool)for v in R],list(R.values())

def forbidden_fold(g):
 ed={E[j]for j in range(28)if g>>j&1};Z=set()
 for a,b in ed:
  others=[h for h in range(8)if h not in(a,b)];fmap={h:j for j,h in enumerate(others)};fmap[a]=fmap[b]=6;anchors=others+[a];base={tuple(sorted((fmap[i],fmap[j])))for i,j in ed if (i,j)!=(a,b)}
  for h,l in F:
   # Already an edge or closing a triangle: it cannot be a possible (six-dimensional) cut enlargement of another sheet.
   if (h,l)not in base and not any(tuple(sorted((h,u)))in base and tuple(sorted((l,u)))in base for u in range(7)if u not in(h,l)):continue
   c,d=anchors[h],anchors[l];Z.add(sum(1<<s for s in range(1,128)if ((s>>a^s>>b)&1)==0 and ((s>>c^s>>d)&1)==0))
 return sorted(Z)

~~~~~~


<a id="item-95b462d42ccd"></a>

### astra_max_plane/seven19_grid_twofold_checker.py

~~~~~~py
"""Independent bounded-denominator reconstruction of every MAXIMAL original hyperplane mapping to a 5D complete cut. In the two free lift coordinates, all incidence lines have coefficients, RHS in {-1,0,1}; maximality forces two independent such lines. Cramer's rule gives denominator at most 2 and |u|,|v|<=2. Unlike arrangement code, try every pair in the nine-by-nine half-integral grid, including all orders and signs."""
from pathlib import Path
import sys,os,json,numpy as np,subprocess
from functools import lru_cache
from itertools import combinations,product
from seven19_seed_price_replay import E,CUT,cube,oracle,replay as inert
@lru_cache(None)
def blocks(df):
 S=[s for s in range(1,128)if df>>s&1];b={}
 for i in range(8):
  col=tuple(s>>i&1 for s in S);b.setdefault(col,[]).append(i)
 return list(b.values())
@lru_cache(None)
def maskclass(df):
 b=blocks(df);return {df&CUT[tuple(sorted((x[0],y[0])))] for x,y in combinations(b,2)}
X=np.array([[(s>>i)&1 for i in range(8)]for s in range(128)],dtype='i2')
@lru_cache(None)
def grid(df):
 b=blocks(df);assert len(b)==6;P=[v[0]for v in b];free=[(j,Q[0])for Q in b for j in Q[1:]];assert len(free)==2
 a=np.zeros((81*15,8),dtype='i2');n=0
 for i,j in combinations(P,2):
  for p,q in product(range(-4,5),repeat=2):
   a[n,i]=2;a[n,j]=2
   for (u,v),z in zip(free,(p,q)):a[n,u]+=z;a[n,v]-=z
   n+=1
 Z=np.packbits(a@X.T==2,axis=1,bitorder='little').copy().view('u8');H={int(v)+(int(w)<<64)for v,w in Z};cm=maskclass(df);assert len(cm)==15 and all((h&df)in cm for h in H);return H
@lru_cache(None)
def maximal_sources(df):
 b=blocks(df)
 if len(b)==6:return grid(df)
 assert len(b)==7;active=[v[0]for v in b];pair=next(q for q in b if len(q)==2);u,v=pair
 # A maximal original row makes the one free split parameter solve at least one independent 0/±1-slope incidence. Thus the extra coefficient is in {-1,0,1}.
 H=set()
 for i,j in combinations(active,2):
  for k in (-1,0,1):
   c=np.zeros(8,'i2');c[i]+=1;c[j]+=1;c[u]-=k;c[v]+=k
   r=np.packbits(X@c==1,bitorder="little").tobytes();H.add(int.from_bytes(r,"little"))
 assert all((h&df)in maskclass(df)for h in H);return H
@lru_cache(None)
def wedges():
 return {CUT[tuple(sorted((i,j)))]&CUT[tuple(sorted((i,k)))]for i in range(8)for j,k in combinations([v for v in range(8)if v!=i],2)}
def chart(e,f):
 df=(cube^CUT[e])&(cube^CUT[f]);h=grid(df);m=maskclass(df);return h,df,m
def budget(gs,B):
 out={}
 for e in gs:
  d=cube^CUT[e];m=maskclass(d);n=7-sum((h&d)in m for h in B)
  if n>0:out[d]=n
  reps=[z[0]for z in blocks(d)];folded={d&CUT[tuple(sorted((i,j)))]:tuple(sorted((i,j)))for i,j in combinations(reps,2)}
  for f in {folded[h&d]for h in B if(h&d)in folded}:
   df=d&(cube^CUT[f]);assert sum((h&df)==0 for h in B)==2
   n=7-sum((h&df)in maskclass(df)for h in B)
   if n>0:out[df]=n
 return out
def check(cert,tmp):
 z=Path(tmp);z.mkdir(exist_ok=True,parents=True);o=json.loads(Path(cert).read_text());g=o['g'];gs=[q for j,q in enumerate(E)if g>>j&1];assert 6<=len(gs)<=8;S=[int(h)for h in o['H']];B=[CUT[e]for e in gs]+S;bb=budget(gs,B);F=oracle(B,gs);L=19-len(B);assert L==o['L'];Z=[(int(d),int(k),int(y))for d,k,y in o['quotas']];assert all(bb.get(d)==k and y>0 and len(blocks(d))in(6,7) for d,k,y in Z)and len({d for d,k,y in Z})==len(Z);D=[max(0,7-sum(h>>i&1 for h in B))for i in range(1,128)];y=o['y'];extra=sum(k*w for d,k,w in Z);goal=sum(i*j for i,j in zip(D,y))+extra;assert goal==o['goal'];hs=set().union(*(maximal_sources(d)for d,k,w in Z))-set(CUT.values());
 if len(gs)<8:hs.update(wedges());
 hs=[h for h in hs if all(h&v for v in F)];wt=lambda h:sum(w for i,w in enumerate(y,1)if h>>i&1)
 cv={d:maskclass(d)for d,k,w in Z};best=max((wt(h)+sum(w for d,k,w in Z if(h&d)in cv[d])for h in hs),default=0);assert L*best<goal,('failed genuine grid price',L*best,goal)
 # All other physical maximal rows have no positive cut reward: price them by a separate full-labelled gather. Price struct uses the positive adjusted target but no geometric bonus.
 inert(cert,z,extra);print('native positive twofold grid',len(Z),len(hs),L*best,goal,flush=True)
if __name__=='__main__':check(*sys.argv[1:])

~~~~~~


<a id="item-a7de6779a941"></a>

### astra_max_plane/seven19_high_quotient_light.py

~~~~~~py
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

~~~~~~


<a id="item-9202ee2ad9fa"></a>

### astra_max_plane/seven19_joint_twofold_original.py

~~~~~~py
"""Seven-dimensional joint capacity relaxation. An actual remaining row which supplies ANY of the designated two-step genuine cut requirements belongs to a finite chart-free arrangement catalogue. Such a row is charged for its same true 127-point incidence, first/second-fold credits and competing single-fold edge budgets. Other rows get independently optimistically chosen hits in each of four layers, no positive quota credit, and are allowed to consume no limiting cut capacity. Floating warm simplex only proposes nonnegative integer price certificates, which this runner checks directly."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import numpy as np,sys,json
from scipy.optimize._highspy._core import _Highs,HighsModelStatus,kHighsInf
from scipy.sparse import csr_matrix
from seven19_twofold_sources import chart,CUBE,CUT,cut,E
from seven19_double_fold import merged
from seven19_layers import signatures
@lru_cache(None)
def shapes():
 a=np.array(list(signatures()),dtype='i4');return np.array([z for z in a if not np.any(np.all(a>=z,axis=1)&np.any(a>z,axis=1))],dtype='i4')
groups=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i],dtype='i4')for i in range(1,5)]
def non(y,new=False):
 order=[g[np.argsort(-y[g],kind='stable')]for g in groups];pref=[np.r_[0,np.cumsum(y[g],dtype='i8')]for g in order];C=shapes();v=np.sum([pref[j][C[:,j]]for j in range(4)],axis=0)
 if not new:return int(max(v))
 want=[] 
 for c in C:
  t=np.zeros(len(y),'i4')
  for g,k in zip(order,c):t[g[:k]]=1
  want.append(t)
 return np.array(want),v
def physical(g,extra,export=False,pool=None):
 gs=[v for i,v in enumerate(E)if g>>i&1];cuts=[cut(*e)for e in gs];B=cuts+list(extra);free=19-len(B);S0=[];P2={};forbid=set();up=[]
 for e,c in zip(gs,cuts):
  diag=CUBE^c;rep=[j for j in range(8)if j not in e]+[e[0]];ed=list(combinations(range(7),2));masks=[diag&cut(rep[a],rep[b])for a,b in ed];R=[b&diag for b in B];ef=[R.count(v)for v in masks];assert max(ef)<=1;S0.append((diag,set(masks),7-sum(ef)));forbid.add(diag)
  for t in combinations(range(7),3):
   T=[ed.index(x)for x in combinations(t,2)];n=sum(ef[j]for j in T)
   assert n<=2
   if n>=1:
    if n==2:
     for j in T:
      if not ef[j]:forbid.add(diag^masks[j])
    elif n==1:up.append(([diag^masks[j]for j in T if not ef[j]],1))
  for j,z in enumerate(masks):
   if ef[j]:
    forbid.add(diag^z);a,b=ed[j];f=tuple(sorted((rep[a],rep[b])));m,di,cs=chart(e,f);P2[di]=(m,cs)
   else:up.append(([diag^z],1))
 S2=[];cand=set();
 for diag,(m,cs)in P2.items():
  R=[b&diag for b in B];assert R.count(0)==2;quota=7-sum(x in cs for x in R);S2.append((diag,cs,quota));forbid.add(diag);cand.update(m)
  for h in cs:
   n=R.count(h);assert n<=2
   if n==2:forbid.add(diag^h)
 # Nonresponding originals cannot gain a positive onefold credit: a newly obtained cut is distinct from every inherited cut (or would repeat); after merging any such inherited edge it remains a cut.
 if pool is not None:cand.update(pool)
 cand=sorted(h for h in cand if h not in CUT and all(h&v for v in forbid));U=len(up);ub=np.array([-v for _,v in up],'i4');D=np.r_[[max(0,7-sum(h>>s&1 for h in B))for s in range(1,128)],[max(0,t)for _,_,t in S0+S2],ub].astype('i4')
 if export:return cand,forbid,D,free
 X=np.array([[(h>>s)&1 for s in range(1,128)]+[int((h&di)in vals)for di,vals,_ in S0+S2]+[-int(any(not(h&v)for v in forbidden))for forbidden,n in up]for h in cand],dtype='i4');return X,D,free,len(S2)
class Sep:
 def __init__(self,X,D,L):
  dim=len(D);self.dim=dim;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.setOptionValue('simplex_strategy',1)
  h.addVars(dim+1,np.zeros(dim+1),np.full(dim+1,kHighsInf));h.addRow(1,1,dim,np.arange(dim,dtype='i4'),np.ones(dim));h.changeColsCost(dim+1,np.arange(dim+1,dtype='i4'),np.r_[-D,L].astype(float));self.rows(X);self.seen=set()
 def rows(self,Q):
  if len(Q)==0:return
  m=csr_matrix(np.c_[Q,-np.ones(len(Q))].astype(float));self.h.addRows(len(Q),np.full(len(Q),-kHighsInf),np.zeros(len(Q)),m.nnz,m.indptr,m.indices,m.data)
 def run(self,X,D,L):
  for j in range(600):
   self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal
   if self.h.getObjectiveValue()>=-1e-7:return None,j
   val=np.array(self.h.getSolution().col_value);y=np.maximum(0,np.rint(val[:-1]*2000000)).astype('i4');z,zv=non(y,True);cap=max(int(np.max(X@y))if len(X)else 0,int(max(zv)));gap=int(D@y)-L*cap
   if gap>0:return (y.tolist(),cap,gap),j
   new=[]
   for row,wt in zip(z,zv):
    key=row.tobytes()
    if wt>=val[-1]*2000000-200 and key not in self.seen:self.seen.add(key);new.append(row)
   if not new:return None,j
   self.rows(np.array(new))
  return None,600
def go(root,K,ledger,scope):
 root=Path(root);K=int(K);out=Path(ledger);out.mkdir(exist_ok=True,parents=True);scope=int(scope)
 if K==0:
  inputs=[(int(q.split()[0]),None)for q in(root/'atlas83.tsv').read_text().splitlines()if int(q.split()[1])>=6 and (not scope or int(q.split()[1])==scope)]
 else:inputs=[(int(d.name.split('-')[0]),d)for d in sorted(root.glob(f'*-{K}'))if(d/'x.keep').exists()]
 for g,d in inputs:
  if d is None:jobs=[(-1,[])]
  else:
   lines=(d/'input').read_text().splitlines();n=int(lines[0].split()[2]);H=[int(z[0])+(int(z[1])<<64)for l in lines[2:2+n]for z in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');key=np.fromfile(d/'x.key','<i4').reshape(-1,K);jobs=[(int(i),[H[j]for j in key[i]])for i in ids]
  for i,extra in jobs:
   f=out/f'{g}-{i}.json'
   if f.exists():continue
   X,D,L,n=physical(g,extra);v,t=Sep(X,D,L).run(X,D,L);f.write_text(json.dumps(dict(graph=g,index=i,columns=len(X),features=len(D),partitions=n,steps=t,proof=v),separators=(',',':')));print(g,i,len(X),len(D),n,t,('gap '+str(v[-1])if v else'OPEN'),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-747b4f5d8705"></a>

### astra_max_plane/seven19_last_five_integer_replay.py

~~~~~~py
"""Small-scratch independent cold proof for BOTH last genuine five-cut graphs at all minimal ranks >=12. No LP, no SAT and no giant native file. Generates the exhaustive real 7D catalogue through an operating system pipe on the fly. For K<=11 the separate source/local-geometry replay applies. Optional 1490-normal aggregate after output path; optional --graph=<mask>."""
from pathlib import Path
import os,sys,subprocess
from seven19_response_rank_input import go
from seven19_trigger_breakpoints import test as sourcecheck
from seven19_layer_caps import run as layer
from seven19_combine_minimized import join
from seven19_response_minimal_terminal import check
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def run(path,base=None,gfilter=0):
 z=Path(path).resolve();assert not z.exists()or not any(z.iterdir());z.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(a):
  u=subprocess.run([str(v)for v in a],cwd=z,env=env,capture_output=True,text=True,check=True);print(u.stdout+u.stderr,end='',flush=True);return u.stdout+u.stderr
 def cc(n,s):
  ex=z/n;cm(['c++','-O3','-std=c++17',P/s,'-o',ex]);return ex
 if base is None:
  from seven19_five_graph_replay import run as cramer
  from seven19_triple_loss_input import run as types
  cramer(z,[]);base=z/'confirmed-types';types('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 atlas=cc('real-directions','seven19_eight_native.cpp');stream=cc('real-max','seven19_price_stream.cpp');ver=cc('integer-roles','seven19_response_price_verify.cpp');csp=cc('physical-bundles','seven19_bundle_exact.cpp')
 for g,nf,bank,sz,nmask in[(57671680,15,'seven19_cycle5_native15.txt',10449776,32766),(178388992,31,'seven19_double_star_native31.txt',8811845,65518)]:
  if gfilter and g!=gfilter:continue
  d=z/f'g{g}';go(d,g,2);sourcecheck(g,d/'input');setup(d,g,base);f=C/bank;cap=d/'cap';r,w=os.pipe()
  try:
   a=subprocess.Popen([str(atlas),str(d/f'{g}.native-in'),f'/dev/fd/{w}'],pass_fds=(w,),stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True);os.close(w);w=-1
   b=subprocess.run([str(stream),str(g),str(f),str(cap)],stdin=r,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=True);os.close(r);r=-1;u,v=a.communicate();assert a.returncode==0;print(u+v+b.stdout+b.stderr,end='',flush=True);assert f'single pass physical {sz} rows, all {nf} original prices'in b.stderr
  finally:
   if w>=0:os.close(w)
   if r>=0:os.close(r)
  res=d/'after-native';o=cm([ver,d/'input','@'+str(cap),f,res]);assert f'actual double masks {nmask}'in o and ('min strict integer gap 39'in o if g==57671680 else'min strict integer gap 49'in o)
  if g==57671680:
   assert check(d/'input',res,12,False)[0]==[]
  else:
   f=C/'seven19_double_star_high33.txt';lc=d/'layer-caps';lr=d/'layer-left';layer(base,f,lc);cm([ver,d/'input','@'+str(lc),f,lr])
   assert join(d/'input',lr,res,d/'intersection',12)==[(4232,12,8)];q=d/'last';q.write_text('4232\n');o=cm([csp,d,q,'--csp']);assert '40015 full propagation nodes' in o and 'leaf selections passing all actual three-cubes 0'in o
   o=cm([csp,d,q,'--csp2']);assert '39950 full propagation nodes' in o and 'leaf selections passing all actual three-cubes 0'in o
  print('PASS independent integral native upper + bundled certificate closes all minimal responding supports >=12 for',g,flush=True)
if __name__=='__main__':
 a=sys.argv[1:];gg=[i for i in a if i.startswith('--graph=')];g=int(gg[0].split('=')[1])if gg else 0
 if gg:a.remove(gg[0])
 run(*a,gfilter=g)

~~~~~~


<a id="item-f839b7a370ab"></a>

### astra_max_plane/seven19_layer_caps.py

~~~~~~py
"""Independently bound each scalar price by sorted prices within the four augmented layers for EVERY source cardinality profile, without Pareto pruning or a nonlinear/LP solver. This deliberately grants all ten double-fold credits to the same extra sheet."""
from pathlib import Path
import sys
def run(geom,price,out):
 lines=Path(geom).read_text().splitlines();n,nf,*r=map(int,lines[0].split());pts=[[(s,i)for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i]for i in range(1,5)];types=set()
 for l in lines[nf+1:]:
  _,d,*a=map(int,l.split());assert sum(a)==2*d;types.add(tuple(sum(sum(a[j]for j in range(7)if s>>j&1)==d for s,_ in gp)for gp in pts))
 assert n==1490 and len(lines)==nf+1+n
 q=Path(price).read_text().splitlines();assert int(q[0])==len(q)-1;all=[]
 from itertools import accumulate
 for l in q[1:]:
  y=list(map(int,l.split()));assert min(y)>=0 and len(y)==137;pref=[[0]+list(accumulate(sorted((y[s-1]for s,_ in gp),reverse=True)))for gp in pts];all.append(max(sum(z[k]for z,k in zip(pref,ct))for ct in types)+sum(y[127:]))
 Path(out).write_text('\n'.join(map(str,all))+'\n');print('independent native layer-only upper capacities',len(all),'over',len(types),'distinct real layer signatures',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-0186ff80f764"></a>

### astra_max_plane/seven19_layer_oracle.py

~~~~~~py
"""A memory-free universal upper oracle for one additional original seven-dimensional row: choose any of the exact 1490 aggregate Cramer/wedge physical four-layer cardinality vectors, then select its points independently per augmented layer. All ten positive double-fold cut flags are granted. The resulting upper bound needs no multi-million-row on-disk matrix, applies across ALL cut graphs, and overestimation is harmless."""
from pathlib import Path
import numpy as np
class Layer:
 def __init__(self,path):
  ls=Path(path).read_text().splitlines();n,nf,*rest=map(int,ls[0].split());rows=[tuple(map(int,l.split()))for l in ls[nf+1:]];assert len(rows)==n==1490;v=np.arange(1,128,dtype='i4');X=np.array([[s>>i&1 for i in range(7)]for s in v],dtype='i4');w=np.array([min(int(s).bit_count(),8-int(s).bit_count())for s in v]);self.groups=[np.flatnonzero(w==i)for i in range(1,5)];a=np.array(rows,dtype='i4');M=X@a[:,2:9].T==a[:,1];ct=np.unique(np.array([M[s].sum(axis=0)for s in self.groups]).T,axis=0);self.ct=np.array([c for j,c in enumerate(ct)if not np.any(np.all(ct>=c,axis=1)&np.any(ct>c,axis=1))],dtype='i4');self.X=[];self.dic={};rr=np.random.default_rng(17239)
  for i in range(30):self.call(rr.integers(0,200,137,dtype='i4'))
  self.nn=len(self.X)
 def call(self,y):
  inds=[g[np.argsort(-y[g],kind='stable')] for g in self.groups];pref=[np.r_[0,np.cumsum(y[g],dtype='i8')]for g in inds];val=sum(p[self.ct[:,i]]for i,p in enumerate(pref))+int(sum(y[127:]));idx=[]
  for c in self.ct:
   a=np.zeros(137,np.uint8);a[127:]=1
   for i,l in enumerate(c):a[inds[i][:l]]=1
   key=a.tobytes();j=self.dic.get(key)
   if j is None:j=len(self.X);self.dic[key]=j;self.X.append(a)
   idx.append(j)
  self.ids=np.array(idx,dtype='i4');self.val=np.array(val,dtype='i4');return int(max(val))
 def get(self,idx):return np.array([self.X[j]for j in idx],dtype=float)

~~~~~~


<a id="item-968b1c382e6e"></a>

### astra_max_plane/seven19_layers.py

~~~~~~py
from itertools import combinations,combinations_with_replacement
from collections import Counter
from pathlib import Path
from math import comb
import sys
P=Path(__file__).parent;W=(660,5,184,243);N=(8,28,56,35);base=(2,12,30,20)
def signatures():
 H={}
 funcs=[tuple(map(int,l.split()))[:9]for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]]
 for d,*a in funcs+[(2,0,0,0,0,0,1,1,2)]:
  if a==[0]*6+[1,1]:continue
  s=[0]*4;z=[0]*128
  for x in range(1,128):
   z[x]=z[x&(x-1)]+a[(x&-x).bit_length()-1]
   if z[x]==d:s[min(x.bit_count(),8-x.bit_count())-1]+=1
  H.setdefault(tuple(s),[]).append((d,*a))
 return H
def solve(p,H,allout=None):
 t=19-p;need=tuple(7*x-p*y for x,y in zip(N,base));D=8820*t-sum(v*w for v,w in zip(need,W));T=sorted([s for s in H if (df:=8820-sum(q*w for q,w in zip(W,s)))<=D],key=lambda s:(sum(q*w for q,w in zip(W,s)),s));assert all(8820>=sum(q*w for q,w in zip(W,s))for s in H);print('cuts',p,'budget',D,'signatures',len(T),'near-orbits',sum(len(H[z])for z in T),flush=True)
 I=tuple(8820-sum(q*w for q,w in zip(W,s))for s in T);trials=surv=0;progress=Counter();samples=[]
 def find(j,r,S,d,ct):
  nonlocal trials,surv
  if j==len(T)-1:
   if I[j]*r>d:return
   trials+=1;ss=tuple(v+r*w-u for v,u,w in zip(S,need,T[j]))
   if min(ss)>=0:
    surv+=1;progress[sum(ss)]+=1
    if allout is not None:allout.append(([(T[i],n)for i,n in enumerate(ct+(r,))if n],ss))
    if len(samples)<5:samples.append((ct+(r,),ss))
   return
  # componentwise envelopes for future layers, exact prune only
  if any(v+r*w<u for v,u,w in zip(S,need,maximum[j])):return
  for n in range(min(r,d//I[j]) + 1 if I[j] else r+1):find(j+1,r-n,tuple(v+n*w for v,w in zip(S,T[j])),d-n*I[j],ct+(n,))
 maximum=[tuple(map(max,zip(*T[j:])))for j in range(len(T))];find(0,t,(0,0,0,0),D,());print('checked',trials,'feasible',surv,'excess',sorted(progress.items()),'examples',samples,flush=True)
if __name__=='__main__':
 H=signatures()
 for p in sys.argv[1:]:solve(int(p),H)

~~~~~~


<a id="item-dfa68132af89"></a>

### astra_max_plane/seven19_lift_fold_counts.py

~~~~~~py
"""Search, never certify nonexistence, by generating feasible integer counts in the rigorous aggregate problem followed by selecting actual orientations. A reported YES is independently checked on 127 original points. Finite failure is not a NO."""
from pathlib import Path
import numpy as np,json,sys,os,time
from seven19_high_quotient_light import Geo
from seven19_distance_fold_group import make
from seven19_orbit_integer import solve
from scipy.optimize import milp,LinearConstraint,Bounds
from itertools import combinations
from collections import Counter
def run(src,pp,side,dir,end):
 g=int(Path(src).stem[1:]);geo=Geo(src);geoJ,good=make(pp,side);A0=np.asarray(geoJ['options']['0']);r=np.random.default_rng(691+g);start=time.monotonic();z=np.load(src);a=np.unpackbits(z['bits'],axis=1,bitorder='little')[:,1:];v=z['v'];E=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];cnt=Counter();seen=set();T=int(z['remainder']);assert np.array_equal(geo.F,np.load(pp)['F'])
 while time.monotonic()<start+end:
  order=r.permutation(len(good));J={**geoJ,'options':{'0':A0[order].tolist()}};zz=solve(J,0,time.monotonic()+2);cnt['agg-'+zz['st']]+=1
  if zz['st']!='yes':continue
  op=tuple(sorted((int(good[order[i]]),int(q))for i,q in zz['wit']))
  if op in seen:continue
  seen.add(op);ns=[len(geo.inds[i])for i,q in op];idx=np.concatenate([geo.inds[i]for i,q in op]);qi=np.array([q for i,q in op]);cc=np.repeat(np.eye(len(qi)),ns,axis=1);B=np.r_[cc,a[idx].T];l=np.r_[qi,z['req']];u=np.r_[qi,np.full(127,np.inf)];ty=milp(c=np.zeros(len(idx)),integrality=np.ones(len(idx)),bounds=Bounds(0,np.repeat(qi,ns)),constraints=LinearConstraint(B,l,u),options={'threads':1,'time_limit':1.1});cnt['n'+str(ty.status)]+=1
  if ty.x is not None:
   x=np.rint(ty.x).astype(int);assert np.array_equal(cc@x,qi)and min(a[idx].T@x-z['req'])>=0;S=[[1,*[int(j in e)for j in range(8)]]for e in E]+[v[i].tolist()for i,q in zip(idx,x)for _ in range(q)];heights=[sum(sum(aa[i]for i in range(8)if s>>i&1)==d for d,*aa in S)for s in range(1,128)];assert len(S)==19 and min(heights)>=7;dst=Path(__file__).parent/'certificate_examples'/f'seven7_native_19_{g}.json';dst.write_text(json.dumps(S)+'\n');print('NATIVE YES',g,Counter(heights),flush=True);return
  if len(seen)%20==0:print(len(seen),dict(cnt),flush=True)
 print('done',g,len(seen),dict(cnt),flush=True)
if __name__=='__main__':run(*sys.argv[1:5],float(sys.argv[5]))

~~~~~~


<a id="item-401b7a014aaa"></a>

### astra_max_plane/seven19_local5_responder.py

~~~~~~py
"""For each surviving physical original source choice, visit all 266 meaningful 5D Boolean sections. Any two-step contraction along known true cuts (including known 1st-step responding sheets) yields an optimal 17-row system which, because it lifts from 18, requires >=7 genuine true cuts. Discover nonnegative integral separating prices on the 31 actual points plus this intrinsic cut quota. No scipy conclusion is accepted without exact 2629-row dot-product recomputation."""
from seven19_backbone_local import parts
from seven19_double_fold import catalog
from seven19_trigger_sources import E
from pathlib import Path
from itertools import combinations
import numpy as np,sys,json
from scipy.optimize._highspy._core import _Highs,HighsModelStatus,kHighsInf
from scipy.sparse import csr_matrix
def go(root,K):
 root=Path(root);K=int(K);L=13-K
 cutm=[sum(1<<s for s in range(1,32)if(s>>i^s>>j)&1)for i,j in combinations(range(6),2)]
 H=list(catalog().tolist())+[h>>1 for h in cutm];H=sorted(set(H));assert len(H)==2629
 A=np.array([[(h>>i)&1 for i in range(31)]+[int(h.bit_count()==16)]for h in H],dtype='i4');assert A[:,-1].sum()==15
 h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.addVars(32,np.zeros(32),np.full(32,kHighsInf));X=csr_matrix(A.astype(float));h.addRows(len(A),np.full(len(A),-kHighsInf),np.ones(len(A)),X.nnz,X.indptr,X.indices,X.data);ix=np.arange(32,dtype='i4')
 sections=[]
 for Q in parts(6):
  ind=[min((t:=sum(Q[i]for i in range(5)if j>>i&1)),255^t)for j in range(1,32)]
  sections.append((Q,ind,sum(1<<j for j in ind)))
 assert len(sections)==266;order=np.arange(266)
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  ids=np.fromfile(d/'x.keep','<i4');g=int(d.name.split('-')[0]);inp=(d/'input').read_text().splitlines();n=int(inp[0].split()[2]);src=[int(q[0])+ (int(q[1])<<64)for l in inp[2:2+n]for q in[l.split()]];edges=[e for j,e in enumerate(E)if g>>j&1];cuts=[sum(1<<s for s in range(1,128)if(s>>i^s>>j)&1)for i,j in edges];known=np.fromfile(d/'x.key','<i4').reshape(-1,K);needs=np.fromfile(d/'x.need','i1').reshape(-1,127);U=(1<<128)-2;cache=[];proof=[];free=[];memo={}
  for i in ids:
   i=int(i);B=cuts+[src[z]for z in known[i]];dm=[];direct=[]
   for q in order:
    Q,ind,S=sections[q];zeros=sum(not bool(S&f)for f in B);assert zeros<=2 or q>=0
    if zeros>=3:direct.append(int(q))
    quota=0
    if zeros==2:
     for c in cuts:
      if c&S:continue
      # First fold diagonal; second vanishing physical sheet must be a true 6D cut of this section.
      if any((a&(U^c)).bit_count()==32 and not a&S for a in B if a!=c):
       quota=7;break
    cnt=sum((S&f).bit_count()==16 for f in B)
    req=list(needs[i,np.asarray(ind)-1])+[max(0,quota-cnt)];dm.append(req)
   if direct:proof.append([i,'three-dead',direct[0]]);continue
   Z=np.array(dm,dtype='i4');found=0
   for val,y,M in cache:
    fail=np.flatnonzero(Z@y>L*M)
    if len(fail):s=int(fail[0]);proof.append([i,int(order[s]),val]);found=1;break
   if found:continue
   # High-density target sections first, but all remain eligible.
   priority=np.argsort(-(Z[:,:31].sum(1)+4*Z[:,31])); 
   for s in priority:
    need=Z[s];key=tuple(need.tolist())
    if key in memo:continue
    h.changeColsCost(32,ix,-need.astype(float));h.run();assert h.getModelStatus()==HighsModelStatus.kOptimal
    if -h.getObjectiveValue()<=L+1e-8:memo[key]=1;continue
    y=np.maximum(0,np.rint(np.asarray(h.getSolution().col_value)*100800)).astype('i4');M=int(np.max(A@y));assert int(need@y)>L*M
    cache.append((len(cache),y,M));proof.append([i,int(order[s]),len(cache)-1]);found=1;break
   if not found:free.append(i)
  out={'K':K,'native_input_after_4D':len(ids),'closed':proof,'prices':[y.tolist()for _,y,_ in cache],'open':free};(d/'five.json').write_text(json.dumps(out,separators=(',',':')));print(g,'5D physical integer prices',len(cache),'close',len(proof),'of',len(ids),'remain',len(free),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-0ee742d19f6d"></a>

### astra_max_plane/seven19_low_girth_check.py

~~~~~~py
"""Privileged one-low-row branches, all other rows must be unit. Nonnegative native integer point price, or exact branch if it survives. No solver NO accepted."""
from pathlib import Path
from itertools import combinations
import numpy as np,json,sys,warnings
from scipy.optimize import linprog
from seven_fixed_unit_fiber import make,cut,Q
from seven19_graph_transfer import forbidden_fold
warnings.filterwarnings('ignore');E=list(combinations(range(8),2))
def main(g,inp,out):
 H,A=make(5040);folds=forbidden_fold(g);mask=[sum(1<<s for s,x in enumerate(h,1)if x)for h in A.T];K=[i for i,z in enumerate(mask)if all(z&f for f in folds)];U=A[:,K];fil=[];ed=[i for i in range(28)if g>>i&1];t=18-len(ed);cert=[]
 for l in Path(inp).read_text().splitlines():
  d,*a=map(int,l.split());h=Q@a==d;m=sum(1<<s for s,x in enumerate(h,1)if x)
  if not all(m&f for f in folds):cert.append({'v':[d,*a],'fold':str(next(x for x in folds if not m&x))});continue
  r=np.maximum(0,7-cut[:,ed].sum(axis=1)-h);J=np.arange(U.shape[1]);p=[];complete=False
  for j in range(20):
   z=linprog(-r.astype(float),A_ub=U[:,J].T,b_ub=np.ones(len(J)),bounds=(0,1),options=dict(threads=1));y=np.rint(z.x*10**6).astype(np.int64);v=y@U[:,J];M=int(max(v));D=int(y@r);p.append(y.tolist())
   if D>t*M:complete=True;break
   jj=J[v>=D-(t-1)*M]; 
   if len(jj)==len(J):break
   J=jj
  cert.append(dict(v=[d,*a],y=p,done=complete,live=len(J)))
 print(g,len(K),[(q.get('done','fold'),q.get('live',0))for q in cert],flush=True);Path(out).write_text(json.dumps(cert,separators=(',',':')))
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2],sys.argv[3])

~~~~~~


<a id="item-fae6e0719bfe"></a>

### astra_max_plane/seven19_mapped_search.py

~~~~~~py
"""Low-memory complete fixed-graph pruning AFTER true low-tail test: map the 1524+ catalog, use only integer prices for deletion, switch to sparse integer proofs or verified positive witnesses. No LP status is a negative result."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
import numpy as np,sys,os,json,subprocess,warnings
warnings.filterwarnings('ignore');P=Path(__file__).parent;E=list(combinations(range(8),2));N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28
def go(server,cat,g,k,m,folder,nt,lowdir,MiP,rd):
 def cmd(q):server.stdin.write(q+'\n');server.stdin.flush();return np.fromstring(server.stdout.readline(),sep=' ',dtype=np.int64)
 ed=[j for j in range(28)if g>>j&1];p=len(ed);t=m-p;r=np.maximum(0,k-sum((N[:,i]+N[:,j]==1).astype(int)for i,j in (E[j]for j in ed)));assert r.shape==(127,);lb,n=map(int,cmd(f'G {g} {k} {m}'));ny=n
 if os.environ.get('SEVEN_19_PRUNE_GIRTH'):
  from seven19_graph_transfer import forbidden_fold
  folds=forbidden_fold(g);n=int(cmd('F '+str(len(folds))+' '+' '.join(str(i)for s in folds for i in(s&((1<<64)-1),s>>64)))[0])
 proof=[];rng=np.random.default_rng(rd+g);sw=lowdir/f'g{g}.p';prior=np.loadtxt(sw,dtype=np.int64,ndmin=2)[:,1:]if sw.exists()else []
 def yy(op,y,top=60):return cmd(op+' '+str(top)+' '+' '.join(map(str,y)))
 def elim(y):
  nonlocal n
  M,S,n=map(int,yy('D',y,0));assert S==r@y;proof.append(np.array(y).tolist());return n==0
 def native(js):return np.unpackbits(np.ascontiguousarray(cat[js]['h']).view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:]
 def indices():
  v=cmd('I');assert v[0]==len(v)-1==n;return v[1:]
 def end(st):
  folder.mkdir(exist_ok=True,parents=True)
  (folder/f'g{g}.json').write_text(json.dumps(dict(g=g,k=k,m=m,lb=lb,status=st,n=n,girth=bool(os.environ.get('SEVEN_19_PRUNE_GIRTH')),weights=proof),separators=(',',':'))+'\n');print(g,p,lb,ny,n,st,flush=True);return st
 for y in prior[:10]:
  if elim(y):return end('dual-no')
  if n<12000:break
 Js=None;best=0
 for run in range(nt):
  if n<=10000:Js=indices()
  else:Js=np.unique(cmd(f'R 350 {int(rng.integers(2**30))}'))
  dV=np.maximum(.01,r+rng.normal(0,[0,.05,.15,.25,.5,.9,.15][run%7],127))
  for it in range(40):
   A=native(Js);z=linprog(-dV,A_ub=A,b_ub=np.ones(len(A)),bounds=(0,1),options=dict(threads=1));assert z.success;y=np.rint(z.x*1000000).astype(int)
   if len(Js)==n:break
   M,S,h,*wi=yy('P',y,36);assert h==len(wi)
   if M<=1000001:break
   K=np.union1d(Js,wi)
   if len(K)==len(Js):break
   Js=K
  if elim(y):return end('dual-no')
 if n<int(os.environ.get('SEVEN_MAP_OUT_LIMIT',30000)):
  J=indices();X=native(J);W=np.packbits(np.c_[np.zeros(n,dtype=np.int8),X],axis=1,bitorder='little');folder.mkdir(exist_ok=True,parents=True);np.savez_compressed(folder/f'g{g}.npz',v=cat[J]['v'],bits=W,weights=np.array(proof),remainder=t,req=r,complete=(lb>=1524))
  if MiP and n<4000:
   B=np.vstack([np.ones(n),X.T]);z=milp(rng.random(n),integrality=np.ones(n),bounds=Bounds(0,t),constraints=LinearConstraint(B,np.r_[t,r],np.r_[t,np.full(127,np.inf)]),options=dict(threads=1,time_limit=MiP,mip_rel_gap=1.))
   if z.x is not None:
    u=np.rint(z.x).astype(int);assert B[0]@u==t and min(B[1:]@u-r)>=0;L=[dict(den=1,mult=1,normal=[int(i in E[j])for i in range(7)])for j in ed]+[dict(den=int(cat[J[i]]['v'][0]),normal=list(map(int,cat[J[i]]['v'][1:8])),mult=int(u[i]))for i in np.flatnonzero(u)];cover=[sum(h['mult']for h in L if sum(c for j,c in enumerate(h['normal'])if x>>j&1)==h['den'])for x in range(128)];assert min(cover[1:])>=k and cover[0]==0;dest=P/'certificate_examples'/f'small7_k{k}_m{m}_native_mapped.json';dest.write_text(json.dumps(dict(n=7,k=k,m=m,planes=L),separators=(',',':'))+'\n');return end('YES')
 return end('open')
if __name__=='__main__':
 files,folder,low=sys.argv[1:4];pmin,pmax,nt,mip,seed=map(int,sys.argv[4:]);S=np.loadtxt(files,dtype=int,ndmin=2);S=[int(g)for g,p,tr in S if pmin<=p<=pmax];r=np.random.default_rng(seed);r.shuffle(S);cat=np.memmap('/tmp/s7cost1524.bin',dtype=dt,mode='r');proc=subprocess.Popen(['/tmp/s19q','/tmp/s7cost1524.bin'],stdin=-1,stdout=-1,text=True)
 for g in S:
  if (Path(folder)/f'g{g}.json').exists():continue
  if go(proc,cat,g,7,19,Path(folder),nt,Path(low),mip,seed)=='YES':break

~~~~~~
