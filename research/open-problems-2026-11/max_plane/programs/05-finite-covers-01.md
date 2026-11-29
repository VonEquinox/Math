# 有限维覆盖与均匀构造：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-7114fafc4fd6"></a>

### astra_max_plane/five17_cycle_nodiam.py

~~~~~~py
"""Can a 5D 17/7 cover preserve C6 avoiding all three diameter cuts? Enumerate every eligible augmented cut multiset, with geometry/cost lower bounds, and test 5D native rows. Non-negative results are validated natively; untested sets not excluded."""
from itertools import product,combinations,permutations
from pathlib import Path
import numpy as np,json,sys,subprocess
from collections import Counter
from five17_graph_support_catalog import F,P
cy=tuple(sorted(tuple(sorted((i,(i+1)%6)))for i in range(6)));sh=tuple(sorted(tuple(sorted((i,(i+2)%6)))for i in range(6)));dd=tuple(sorted(set(F)-set(cy)-set(sh)))
def all0():
 aut=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)];T=np.array([[F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in aut]);cuts=np.array([[F.index(e)in [F.index(z)for z in cy]for e in F]])[0];masks=[];r=[];b=[1]
 def go(i):
  if i==6:
   n=len(b)-1
   if n not in (1,2,3,4):return
   masks.append([int(any(z>>i&1 and z>>j&1 for z in b))for i,j in F]);r.append(17-[0,7,11,13,15][n]);return
  for j in range(len(b)):b[j]|=1<<i;go(i+1);b[j]^=1<<i
  b.append(1<<i);go(i+1);b.pop()
 go(1);D=np.array(masks);rng=np.array(r);I=[F.index(z)for z in cy];J=[F.index(z)for z in sh];Q={};allb=np.array(list(product(range(3),repeat=6)));X=np.zeros((len(allb),15),dtype=int);X[:,J]=allb
 for a in product(range(1,3),repeat=6):
  X[:,I]=a;jj=np.flatnonzero((X@D.T<=rng).all(axis=1))
  for j in jj:
   v=X[j]
   if sum(v)<=7 or not np.any(v[J]):continue
   k=min(tuple(q)for q in v[T]);Q[k]=1
 return sorted(Q,key=lambda x:(sum(x),x))
if __name__=='__main__':
 R=all0();print('NO-DIAM independent rooted multigraph candidates',len(R),Counter(map(sum,R)),flush=True);dr=Path(sys.argv[1]);dr.mkdir(exist_ok=True,parents=True);(dr/'multis.json').write_text(json.dumps(R,default=int,separators=(',',':')))
 for j,s in enumerate(R):
  gg=','.join(''.join(map(str,e))for e,q in zip(F,s)for _ in range(q));o=dr/f'm{j}';o.mkdir(exist_ok=True);print(j,sum(s),gg,flush=True);subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+gg,o,sys.argv[2]],stdout=(o/'log').open('w'));st=Counter(json.load(open(f))['st']for f in o.glob('case*.json'));print(j,dict(st),flush=True)
  if st['yes']:break

~~~~~~


<a id="item-393a86e2673a"></a>

### astra_max_plane/five17_cycle_one_chord.py

~~~~~~py
"""Cold certificate: 17/7 exactly 7 true cuts containing C6 require an opposite diagonal; the surviving opposite type has a native witness. No LP in replay."""
from pathlib import Path
import json,gzip,sys
import numpy as np
from five17_cycle_typed import make,P
from five17_cycle_support_replay import valid_counts
from seven19_orbit_proof import test
cy=[tuple(sorted((i,(i+1)%6)))for i in range(6)]
def run(src=None):
 D=P/'certificate_examples'/'five17_C6_short_chord_prices.json.gz'
 J,*_=make(cy+[(0,2)]);T=json.load(open(P.parent/'astra_cube6/small/sig5-7-17-7.json'))['types'];assert valid_counts(7)=={tuple(sorted((tuple(T[i]),n)for i,n in sig))for e,sig in J['profiles']}
 if src:
  src=Path(src);z=[json.load(open(src/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(b['st']=='NO'for b in z)
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump([b['tree']for b in z],f,separators=(',',':'))
 z=json.load(gzip.open(D,'rt'));assert len(z)==len(J['profiles']);print('short-chord impossible',len(z),'profiles',sum(test(J,k,b)for k,b in enumerate(z)),'nodes',flush=True)
 # Independent 31-row evaluation. The native certificate does not need a catalogue.
 H=json.load(open(P/'certificate_examples'/'five_C6_c7_native.json'));native=np.array([[int(sum(a[i]for i in range(6)if s>>i&1)==d)for s in range(1,32)]for d,*a in H]);gg=[tuple(i for i in range(6)if a[i]==d)for d,*a in H if sorted(a)==[0]*4+[d]*2];assert sorted(gg)==sorted(cy+[(0,3)])and len(H)==17 and native.sum(axis=0).min()>=7;print('PASS opposite chord works, native minimum',native.sum(axis=0).min(),flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-8d21acccb531"></a>

### astra_max_plane/five17_cycle_support_replay.py

~~~~~~py
"""Cold check of native no-chord theorem. Independently enumerate all integer layer frequencies from native sheets and integer inequalities, regenerate 203 subspace cut-cost rows, replay exact branch/prices. Numerical solvers not called."""
from five17_cycle_typed import make
from five17_cycle_support_runner import reps,cy,P
from seven19_orbit_proof import test
from five7_cut_frontier import gen
from itertools import combinations
from pathlib import Path
import numpy as np,json,gzip,sys
T=P/'certificate_examples'/'five17_no_chord_cycle_prices.json.gz'
def valid_counts(c):
 A,C,H=gen();lev=np.array([min(s.bit_count(),6-s.bit_count()) for s in range(1,32)]);W=np.eye(3,dtype=int)[lev-1];T=sorted(set(map(tuple,(A@W)[~C.astype(bool)])));Wts=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1],[3,2,3],[5,2,1],[0,1,1],[2,1,3],[1,2,3]],dtype=int);S=np.array(T)@Wts.T;M=np.maximum.accumulate(S[::-1],axis=0)[::-1];R=np.array((6,15,10))*7-np.array((2,8,6))*c;ans=set();q=[]
 def rec(i,n,r,s):
  if not n:
   if r.max()<=0:ans.add(tuple(q));return
   return
  if i==len(T)or any(r>n*M[i]):return
  for j in range(n+1):
   if j and sum(T[i])<12 and s+j>min(2*c-10,3*c-17):break
   if j:q.append((T[i],j))
   rec(i+1,n-j,r-j*S[i],s+(j if sum(T[i])<12 else 0))
   if j:q.pop()
 rec(0,17-c,R@Wts.T,0);return ans

def run(src=None):
 if src:
  src=Path(src);D={}
  for i,s in enumerate(reps()):
   dr=src/f'r{i}';J=json.loads((dr/'geometry.json').read_text());L=[json.loads((dr/f'case{k:04d}.json').read_text())for k in range(len(J['profiles']))];assert all(z['st']=='NO'for z in L);D[','.join(''.join(map(str,e))for e in s)]=[z['tree']for z in L]
  with gzip.open(T,'wt',compresslevel=9)as fp:json.dump(D,fp,separators=(',',':'))
 D=json.load(gzip.open(T,'rt'));nc={};m0=0;nd=0
 for i,s in enumerate(reps()):
  c=6+len(s);J,*rest=make(list(cy)+list(s));nt=','.join(''.join(map(str,e))for e in s);Q=D[nt];assert len(Q)==len(J['profiles']);tab=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text())['types'];seen={tuple(sorted((tuple(tab[i]),n)for i,n in p))for e,p in J['profiles']};nc.setdefault(c,valid_counts(c) if c not in nc else None);assert seen==nc[c],(c,len(seen),len(nc[c]));num=sum(test(J,k,x)for k,x in enumerate(Q));m0+=len(Q);nd+=num;print('verified',i,c,len(Q),num,flush=True)
 print('PASS all marked cycle-only 5D17/7 cases: 6 cuts uses the separate exact classification, all 7–12 cases:',m0,'profiles',nd,'proof nodes',flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-3621a4d44a1e"></a>

### astra_max_plane/five17_cycle_support_runner.py

~~~~~~py
from pathlib import Path
from itertools import combinations, permutations
from collections import Counter
import json,sys,subprocess,os
P=Path(__file__).resolve().parent;cy=tuple(tuple(sorted((j,(j+1)%6)))for j in range(6));G=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)]
def reps():
 R={}
 for r in range(1,7):
  for s in combinations(cy,r):
   key=min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in G);R[key]=s
 return sorted(R,key=lambda z:(len(z),z))
if __name__=='__main__':
 dr=Path(sys.argv[1]).resolve();dr.mkdir(exist_ok=True,parents=True);sec=float(sys.argv[2]);print('graphs',len(reps()),flush=True)
 for no,s in enumerate(reps()):
  code=','.join(''.join(map(str,e))for e in s);dd=dr/f'r{no}';lf=dr/f'r{no}.log';args=[sys.executable,P/'five17_cycle_typed.py',code,dd,str(sec)]
  with lf.open('a')as fp:q=subprocess.run(args,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=fp,stderr=fp)
  st=Counter(json.loads(f.read_text())['st']for f in dd.glob('case*.json'));print(no,code,dict(st),flush=True)
  if st['yes']:break

~~~~~~


<a id="item-f7eabf1b9f7f"></a>

### astra_max_plane/five17_cycle_typed.py

~~~~~~py
"""All 98 layer/signature multisets of seven-cut 5D17/7 normalized including true wedges, exposed to complete individual 31-point and every coordinate-diagonal lower constraint. Output exact disjunctive integer price trees or certified positive original masks. No invariance imposed on original solutions."""
from pathlib import Path
from itertools import combinations
import json,numpy as np,sys,time,os
from five7_cut_frontier import gen
from seven19_orbit_integer import solve
P=Path(__file__).resolve().parent
def make(cg,cap=4):
 A,C,H=gen();I=np.flatnonzero(C==0);K={v:j for j,v in enumerate(H)};J0=[K[(1,*[int(i in e)for i in range(6)])]for e in cg];r=7-A[J0].sum(axis=0);lev=np.array([min(s.bit_count(),6-s.bit_count())-1 for s in range(1,32)]);Q=np.eye(3,dtype=int)[lev];Z=A@Q;c=len(cg);full=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text());sigs=list(map(tuple,full['types']));qset=[sigs.index(tuple(u))for u in Z[I]];pn=17-c;O={};N={};sec=5;d=r.tolist();F=[A[I]];blk=[1];SF=[];D=[];native=np.array([sum(1<<int(h)for h in np.flatnonzero(A[i]))for i in I],dtype=np.uint64)
 def rec(j):
  if j==6:
   dim=len(blk)-1
   if not 1<=dim<=4:return
   M=sum(1<<(s-1)for s in range(1,32)if all((s&m)in(0,m)for m in blk));intr=sum(any(m>>i&1 and m>>j&1 for m in blk)for i,j in cg);lf=[0,7,11,13,15][dim];aa,bb={1:(1,7),2:(1,21),3:(3,50),4:(3,55)}[dim];z=np.bitwise_count(native&np.uint64(M));neg=z==0;cut=z==1<<(dim-1);SF.extend((-neg.astype(np.int8),cut.astype(np.int8)-aa*neg));D.extend([lf-(17-intr),bb-aa*(17-intr)-(c-intr)]);return
  for k in range(len(blk)):blk[k]|=1<<j;rec(j+1);blk[k]^=1<<j
  blk.append(1<<j);rec(j+1);blk.pop()
 rec(1);G=np.stack(SF,axis=1);# only omit constraints individually trivial for every choice
 keep=(pn*G.min(axis=0)<D);F.append(G[:,keep]);d+=np.array(D)[keep].tolist();X=np.concatenate(F,axis=1);npnt=len(lev);eligible=(X+(pn-1)*np.max(X,axis=0)>=d).all(axis=1);zz=np.array(qset)
 for j in range(len(sigs)):
  u=(zz==j)&eligible;O[str(j)]=X[u].tolist();N[j]=I[u].tolist()
 L=[]
 for x in full['options']:
  if sum(v for s,v in zip(sigs,x)if sum(s)<12)>min(2*c-10,3*c-17):continue
  e=np.array(x)@np.array(sigs)+np.array((2,8,6))*c-7*np.array((6,15,10));assert e.min()>=0;L.append((e.tolist(),[(j,n)for j,n in enumerate(x)if n]))
 return {'options':O,'profiles':L,'target':d,'layers':lev.tolist()},N,H,A,J0
if __name__=='__main__':
 raw=sys.argv[1];cg=([tuple(map(int,z))for z in raw[1:].split(',')]if raw[:1]=='G'else [tuple(sorted((i,(i+1)%6)))for i in range(6)]+[tuple(map(int,z))for z in raw.split(',')]);J,ix,H,A,st=make(cg);dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);print('number profiles',len(J['profiles']),'dimensions',len(J['target']),flush=True);(dr/'geometry.json').write_text(json.dumps({**J,'cutgraph':cg},separators=(',',':')));sec=float(sys.argv[3]);R=Counter()if False else {};idx=range(len(J['profiles']))if len(sys.argv)<5 else list(map(int,sys.argv[4].split(',')))
 for k in idx:
  f=dr/f'case{k:04d}.json';old=json.loads(f.read_text())if f.exists()else None
  if old and old['st']in('yes','NO'):continue
  out=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(out,separators=(',',':')));R[out['st']]=R.get(out['st'],0)+1
  if out['st']=='yes':
   ids=np.concatenate([np.array(ix[i],dtype=int)for i,c in J['profiles'][k][1]]);chosen=st+[int(ids[j])for j,v in out['wit']for _ in range(v)];assert len(chosen)==17 and np.min(A[chosen].sum(axis=0))>=7;dest=P/'certificate_examples'/(('five_G_'+raw[1:].replace(',','-')if raw[:1]=='G'else 'five_C6_c'+str(len(cg)))+'_native.json');dest.write_text(json.dumps([H[x]for x in chosen],separators=(',',':'))+'\n');print('NATIVE YES',k,len(cg),flush=True);break
  if k%10==0:print(k,out['st'],out.get('nodes',0),flush=True)
 print('run summary',R,flush=True)

~~~~~~


<a id="item-74475f567113"></a>

### astra_max_plane/five17_distinct_min.py

~~~~~~py
"""Sharp minimum number of genuinely distinct cut hyperplanes, 5D/17/7. Independent exact cold verifier, positive native witness. No solver used."""
import json,gzip,sys
from itertools import combinations,permutations
from pathlib import Path
from five17_graph_support_catalog import P,F,recs,diagonal
from five17_cycle_support_replay import valid_counts
from five17_cycle_typed import make
from seven19_orbit_proof import test
from functools import cache
allc=cache(valid_counts)
def reps():
 t={sum(1<<j for j in s)for s in combinations(range(15),4)};G=[]
 while t:
  g=min(t);E=[a for j,a in enumerate(F)if g>>j&1];G.append(g);t-={sum(1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in E)for p in permutations(range(6))}
 return G
def run(src=None):
 dt=P/'certificate_examples'/'five17_four_edge_support_prices.json.gz';rr=reps();assert len(rr)==9
 if src:
  src=Path(src);S={}
  for g in rr:
   S[str(g)]=[];E,R=recs(g)
   for j,s in enumerate(R):
    if diagonal(E+list(s)):S[str(g)].append(None);continue
    dr=src/str(g)/f'r{j}';J=json.load(open(dr/'geometry.json'));L=[json.load(open(dr/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(q['st']=='NO'for q in L);S[str(g)].append([q['tree']for q in L])
  with gzip.open(dt,'wt',compresslevel=9)as f:json.dump(S,f,separators=(',',':'))
 S=json.load(gzip.open(dt,'rt'));tot=[0,0,0,0]
 for g in rr:
  E,R=recs(g);assert len(S[str(g)])==len(R)
  for s,t in zip(R,S[str(g)]):
   cg=E+list(s);c=len(cg)
   if diagonal(cg):assert t is None;tot[0]+=1;continue
   J,*_=make(cg);tt=json.load(open(P.parent/f'astra_cube6/small/sig5-7-17-{c}.json'))['types'];assert {tuple(sorted((tuple(tt[i]),j)for i,j in l))for e,l in J['profiles']}==allc(c)and len(t)==len(J['profiles']);tot[1]+=1;tot[2]+=len(t);tot[3]+=sum(test(J,k,b)for k,b in enumerate(t))
 # 0--3 distinct cannot reach c=7, and c=6 already requires all 6 edges distinct.
 f=P/'certificate_examples'/'five_G_01-02-03-04-05-01-02-03-04_native.json';H=json.load(open(f));cut=[tuple(i for i in range(6)if a[i]==d)for d,*a in H if sorted(a)==[0]*4+[d]*2];h=[sum(sum(a[i]for i in range(6)if s>>i&1)==d for d,*a in H)for s in range(1,32)];assert len(H)==17 and len(cut)==9 and len(set(cut))==5 and min(h)==7;print('PASS sharp distinct-cut minimum 5: dim cases,typed cases,profiles,proof nodes',tot,'positive histogram',sorted((v,h.count(v))for v in set(h)),flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-220b08fa0e71"></a>

### astra_max_plane/five17_five_support_unique.py

~~~~~~py
"""Among all 5D17/7 real covers with exactly five *different* cut edges, only a spanning five-star is possible; it needs at least 9 actual cuts. Recompute all 15 simple graphs, exact disjunctions for duplicates and every 31-point negative price. The one affirmative star example is in five17_distinct_min.py."""
from five17_distinct_min import P,F,diagonal,recs,allc
from five17_cycle_typed import make
from seven19_orbit_proof import test
from itertools import combinations,permutations
from pathlib import Path
import sys,json,gzip
D=P/'certificate_examples'/'five17_five_support_prices.json.gz'
def reps():
 t={sum(1<<j for j in s)for s in combinations(range(15),5)};G=[]
 while t:
  g=min(t);E=[q for j,q in enumerate(F)if g>>j&1];G.append(g);t-={sum(1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in E)for p in permutations(range(6))}
 assert len(G)==15;return G
def run(src=None):
 L=reps()
 if src:
  src=Path(src);U={}
  for g in L:
   E,R=recs(g);U[str(g)]=[]
   for j,s in enumerate(R):
    if g==31 and len(s)>=4:break
    if diagonal(E+list(s)):U[str(g)].append(None);continue
    dr=src/str(g)/f'r{j}';J=json.load(open(dr/'geometry.json'));z=[json.load(open(dr/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(t['st']=='NO'for t in z),(g,j);U[str(g)].append([t['tree']for t in z])
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump(U,f,separators=(',',':'))
 U=json.load(gzip.open(D,'rt'));tot=[0,0,0,0]
 for g in L:
  E,R=recs(g);p=U[str(g)];n=0
  for j,s in enumerate(R):
   if g==31 and len(s)>=4:break
   n+=1;tr=p[j];cg=E+list(s);c=len(cg)
   if diagonal(cg):assert tr is None;tot[0]+=1;continue
   J,*_=make(cg);tb=json.load(open(P.parent/f'astra_cube6/small/sig5-7-17-{c}.json'))['types'];assert {tuple(sorted((tuple(tb[i]),m)for i,m in z))for e,z in J['profiles']}==allc(c);assert len(J['profiles'])==len(tr);tot[1]+=1;tot[2]+=len(tr);tot[3]+=sum(test(J,k,y)for k,y in enumerate(tr))
  assert n==len(p);print(g,n,tot,flush=True)
 print('PASS 15 graph classes: only 5-star feasible; at least nine total copies',tot,flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-584d7070b641"></a>

### astra_max_plane/five17_fractional_cold.py

~~~~~~py
"""Independent integer check of exact endpoint 1511/252. Binary parent-splitting orientations may be convexly mixed, with each of 17 rows carrying unit total weight. Requires only the complete 5D raw catalogue and a 2 KiB numerical certificate, not an optimization solver."""
from five17_split_fractional_frontier import arrays,Q,P
from pathlib import Path
import numpy as np,json,gzip
L,T,A=arrays();b,ps,cert,_=json.load(gzip.open(P/'certificate_examples'/'five17_split_fractional_threshold.json.gz','rt'));b=Q(b);j,dx,x,pp=cert;W=np.array(ps,dtype=int);assert W.min()>=0 and min(W.sum(axis=1))>0;t0=np.array([t for t,o in T]);M=np.array([np.max(a@W.T,axis=0)for a in A]);hi=M[t0].sum(axis=1);assert np.all(np.any(hi*b.denominator<=2*W.sum(axis=1)*b.numerator,axis=1));x=np.array(x);i=0;z=np.zeros(16,dtype=int);assert x.min()>=0
for q in t0[j]:
 v=A[q];n=len(v);w=x[i:i+n];assert w.sum()==dx;z+=v.T@w;i+=n
assert len(x)==i and Q(int(min(z)),2*dx)==b;print('PASS global fractional splitting threshold',b,'distance below six',6-b,'price vectors',len(W),'native rational mixture denominator on symmetrized complement pairs',dx,'original complement-averaged denominator at most',2*dx,flush=True)

~~~~~~


<a id="item-5fd47388d99a"></a>

### astra_max_plane/five17_frozen_graph.py

~~~~~~py
"""Native necessary resource LP/IP for a prescribed six-label cut multigraph; all normalized noncut sheets, including wedges. Successful solutions are validated by original integer equations; no unsuccessful solver status used in a proof."""
from five7_cut_frontier import gen
import numpy as np,sys,json,os
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
from functools import cache
P=Path(__file__).parent
def graph(cg,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint
 A,C,H=gen();I=[int(i)for i in np.flatnonzero(C==0)];K={v:i for i,v in enumerate(H)};J=[K[(1,*[int(i in e) for i in range(6)])]for e in cg];shape=Counter(cg);L=[p for p in permutations(range(6))if Counter(tuple(sorted((p[i],p[j])))for i,j in cg)==shape];target=7-A[J].sum(axis=0);N=17-len(cg);ident=tuple(range(6));G=[set(L)];
 for p in L:
  o={ident};q=p
  while q not in o:o.add(q);q=tuple(q[j]for j in p)
  if o not in G:G.append(o)
 freq=len(cg);D=4*freq-13;ilev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);map0={k:j for j,k in enumerate(sorted(set(shape)))};S=[]
 # Harmonic power weighted root bounds, single fold 4D: 3m+c>=55; pair disjoint/adjacent fold 3D: 3m+c>=50; etc. Direct native masks in the selected 31 basis.
 from seven19_partition_constraints import allfold
 from functools import lru_cache
 blk=[1];Fs=[]
 def rec(j):
  if j==6:
   d=len(blk)-1
   if not 1<=d<=4:return
   fold=sum(1<<(s-1)for s in range(1,32)if all((s&m)in(0,m)for m in blk));intr=sum(any(m>>i&1 and m>>j&1 for m in blk)for i,j in cg);lf=[0,7,11,13,15][d];aa,bb={1:(1,7),2:(1,21),3:(3,50),4:(3,55)}[d];Fs.append((fold,len(blk),17-lf-intr,bb-aa*(17-intr)-(len(cg)-intr),aa));return
  for k in range(len(blk)):blk[k]|=1<<j;rec(j+1);blk[k]^=1<<j
  blk.append(1<<j);rec(j+1);blk.pop()
 rec(1);native=np.array([sum(1<<int(h)for h in np.flatnonzero(A[i]))for i in I],dtype=np.uint64);rr=[];rb=[]
 for m,b,nb,rv,aa in Fs:
  z=np.bitwise_count(native&np.uint64(m));emp=z==0;nn=z==1<<(b-2);rr.extend([-emp.astype(np.int16),nn.astype(np.int16)-aa*emp]);rb.extend([-nb,rv]);
 # All 31 native demands plus complete direct fold-induced costs.
 F=np.c_[A[I],-((A[I].sum(axis=1)<12).astype(int)),np.stack(rr,axis=1)];D0=np.r_[target,-min(2*len(cg)-10,3*len(cg)-17),rb];F=F.astype(np.int16);good=np.ones(len(I),dtype=bool)
 for j in range(len(D0)):
  best=F[:,j].max();good&=F[:,j]+(N-1)*best>=D0[j]
 I=np.asarray(I)[good];F=F[good];S0={v:j for j,v in enumerate(I)}
 for aut in sorted(G,key=lambda g:-len(g)):
  rem=set(I);O=[];FV=[]
  while rem:
   k=min(rem);d,*v=H[k];o={K[(d,*[v[i]for i in p])]for p in aut};rem-=o
   if not o<=S0.keys():continue
   O.append(list(o));FV.append(F[[S0[i]for i in o]].sum(axis=0))
  aa=np.array(FV).T;sz=np.array([len(o)for o in O]);U=N//sz;# Drop always-satisfied rows and equal twinned constraints for exact IP suggestion.
  rhs=D0;keep=N*aa.min(axis=1).astype(int)<rhs*sz.max();a=aa[keep];k=rhs[keep];a=np.vstack([a,sz]);lo=np.r_[k,N];hi=np.r_[[np.inf]*len(k),N];z=milp(np.zeros(len(O)),integrality=np.ones(len(O)),bounds=Bounds(0,U),constraints=LinearConstraint(a,lo,hi),options={'threads':1,'time_limit':sec});
  if z.x is not None:
   v=np.rint(z.x).astype(int);ids=J+[k for o,n in zip(O,v)for _ in range(n)for k in o];assert len(ids)==17 and min(A[ids].sum(axis=0))>=7;rec=[H[i]for i in ids];nm='-'.join(''.join(map(str,e))for e in cg);(P/'certificate_examples'/('five17_C6_'+nm+'.json')).write_text(json.dumps(rec,separators=(',',':'))+'\n');print('NATIVE YES',nm,len(cg),len(aut),flush=True);return True
 return False
if __name__=='__main__':
 cy=[tuple(sorted((i,(i+1)%6))) for i in range(6)];c=int(sys.argv[1]);sec=float(sys.argv[2]);E=list(combinations(range(6),2));per=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)];from itertools import combinations_with_replacement as mr
 T=set()
 for gg in mr(E,c-6):
  w=tuple(sorted(min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in gg))for p in per)));T.add(w)
 for a in sorted(T):
  print('begin',a,flush=True)
  if graph(cy+list(a),sec):break

~~~~~~


<a id="item-1c1429a62463"></a>

### astra_max_plane/five17_graph_support_catalog.py

~~~~~~py
"""Five-dimensional 17/7: classify fixed distinct augmented cut support. Each multiplicity <=2 by f(4,7)=15. Six-edge supports with native six-cut template already known feasible; the six missing isotypes are tested with any repetitions. Binary duplicate subsets are taken up to exact stabilizer. All graph-invalid exits have explicit diagonal deaths."""
from itertools import combinations,permutations
from pathlib import Path
from collections import Counter
import json,sys,os,subprocess
from five17_cycle_support_runner import P
F=list(combinations(range(6),2))
def recs(g):
 E=[e for j,e in enumerate(F)if g>>j&1];G=[p for p in permutations(range(6))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];R=set()
 for q in range(len(E)+1):
  if len(E)+q<=6:continue
  for s in combinations(E,q):R.add(min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in G))
 return E,sorted(R,key=lambda z:(len(z),z))
def diagonal(cg):
 blk=[1]
 def rec(j):
  if j==6:
   dim=len(blk)-1;m=17-sum(any(a>>i&1 and a>>j&1 for a in blk)for i,j in cg)
   return dim in(1,2,3,4)and m<(0,7,11,13,15)[dim]
  for k in range(len(blk)):
   blk[k]|=1<<j;z=rec(j+1);blk[k]^=1<<j
   if z:return True
  blk.append(1<<j);z=rec(j+1);blk.pop();return z
 return rec(1)
if __name__=='__main__':
 dr=Path(sys.argv[1]);dr.mkdir(exist_ok=True,parents=True);gs=list(map(int,sys.argv[2].split(',')));sec=float(sys.argv[3]);
 for g in gs:
  E,R=recs(g);folder=dr/str(g);folder.mkdir(exist_ok=True);print('support',g,'subclasses',len(R),flush=True)
  for j,s in enumerate(R):
   cg=E+list(s);dd=folder/f'r{j}';dd.mkdir(exist_ok=True);log=dd/'run.log'
   if diagonal(cg):(dd/'diagonal.txt').write_text('x');continue
   inp=','.join(''.join(map(str,e))for e in cg)
   # use general fixed multiset as direct argument; see typed driver --direct:
   q=subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+inp,dd,str(sec)],stdout=log.open('a'),stderr=subprocess.STDOUT)
   if q.returncode:print(g,j,'error',q.returncode,flush=True);continue
   st=Counter(json.loads(p.read_text())['st']for p in dd.glob('case*.json'));print(g,j,inp,dict(st),flush=True)
   if st['yes']:break

~~~~~~


<a id="item-246eb0cbc5a7"></a>

### astra_max_plane/five17_lift_elementary_prices.py

~~~~~~py
"""Short label-dependent prices for one-split impossibility. Search a few elementary weight types on the 16 complement classes using relabelings of at most two labels. Finite testing obtains an explicit catalogue; claimed coverage always verified directly."""
from five17_raw_template_library import get0,P
from five17_single_lift import systems
from collections import Counter
from itertools import combinations,product,permutations
import numpy as np
L,T=systems();T=np.array([t for t,o in T],dtype=int);S0=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);U0=np.array([s if s.bit_count()<=2 else s^31 for s in range(32)],dtype=int);SZ=np.array([s.bit_count()for s in U0]);org=[]
for d,*a in L:
 u=S0@a[:5];org.append(np.array([u==s for s in sorted(set(u))],dtype=int))
def get(q):
 # optional distinguished label0, or distinguished 2-subset {0,1}; weight a short-side by its size and its intersection count with distinguished set.
 k=(1<<q)-1;col=[(s.bit_count(),(s&k).bit_count())for s in U0];bins=sorted(set(col));B=np.eye(len(bins),dtype=int)[[bins.index(x)for x in col]];rst=[];dx=[]
 for a in org:
  m=sorted(set(map(tuple,a@B)));key=tuple(m)
  if key not in rst:rst.append(key)
  dx.append(rst.index(key))
 idx={h:i for i,h in enumerate(L)};allD=[];dist=list(combinations(range(5),q))
 for ss in dist:
  p=list(ss)+[i for i in range(5)if i not in ss]+[5];tab=np.array([dx[idx[(d,*[aa[j]for j in p])]]for d,*aa in L]);allD.append(np.eye(len(rst),dtype=np.int16)[tab[T]].sum(axis=1,dtype=np.int16))
 aa=np.stack(allD,axis=1);v,ix=np.unique(aa.reshape(-1,len(rst)),axis=0,return_inverse=True);return B,[np.array(a)for a in rst],v,ix.reshape(len(T),len(dist)),dist,bins
def search(q):
 B,rst,v,ix,dist,bins=get(q);print(q,'bins',bins,'row orbits',len(rst),'cover types',len(v),flush=True);c=Counter();D={};au=None
 def batch(w):
  nonlocal au
  a=np.stack([(u@w.T).max(axis=0)for u in rst]);gap=6*(B.sum(axis=0)@w.T)-v@a;pos=gap[ix].max(axis=1)>0;h=pos.sum(axis=0)
  if au is None:au=pos.any(axis=1)
  else:au|=pos.any(axis=1)
  for j in np.flatnonzero(h>=1):
   p=bytes(np.packbits(pos[:,j]));x=tuple(w[j]);old=D.get(p)
   if old is None or (sum(x),max(x),x)<(sum(old),max(old),old):D[p]=x
 # Search small weights; all positive messages must be inferrable by direct score not numerical optimizer. Restrict empty >=3 since both LP and all prior certificates give this weight largest.
 N=5 if q==1 else 6;ww=[]
 for x in product(range(1,25),*(range(0,7)for i in range(2)),*(range(0,4)for i in range(N-3))):
  if not min(max(x[1:]),max(x[3:]))or np.gcd.reduce(x)>1:continue
  ww.append(x)
  if len(ww)==180:batch(np.array(ww));ww=[]
 if ww:batch(np.array(ww))
 shapes=list(D);hs=np.array([np.unpackbits(np.frombuffer(y,dtype=np.uint8))[:len(T)]for y in shapes],dtype=bool);left=au.copy();sel=[]
 while left.any():
  j=np.argmax(hs[:,left].sum(axis=1));sel.append((list(map(int,D[shapes[j]])),int(hs[j,left].sum())));left[hs[j]]=False
 print('marked cardinal',q,'covers',int(au.sum()),'best',int(hs.sum(axis=1).max()),'number masks',len(D),'greedy short dictionary',sel,flush=True);return sel
if __name__=='__main__':
 import sys
 for z in sys.argv[1:]:search(int(z))

~~~~~~


<a id="item-2aa4444c328b"></a>

### astra_max_plane/five17_lift_shortprice.py

~~~~~~py
"""Find short unordered and marked prices for no-six-cut lift. Simple integer enumeration, no assertions beyond exact price slack."""
from five17_single_lift import systems
from itertools import combinations,product
from collections import Counter
import numpy as np
L,T=systems();Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)]);opts=[]
for d,*a in L:
 v=Z@a[:5];opts.append(np.array([v==s for s in sorted(set(v))],dtype=int))
T=np.array([tt for tt,o in T]);b=np.minimum(Z.sum(1),5-Z.sum(1));S=np.eye(3,dtype=int)[b];L2=[np.unique(v@S,axis=0)for v in opts];words=np.array(list(product(range(1,101),range(0,31),range(0,21))),dtype=np.int32);best=(0,None);cover=np.zeros(len(T),dtype=bool);tr=np.arange(len(T))
for s in range(0,len(words),200):
 w=words[s:s+200];cost=np.stack([(o@w.T).max(0)for o in L2]);score=(6*(S.sum(0)@w.T)-cost[T].sum(axis=1));hit=score>0;v=hit.sum(axis=0);j=np.argmax(v)
 if v[j]>best[0]:best=(int(v[j]),w[j].tolist())
 cover|=np.any(hit,axis=1)
print('single best count,w',best,'union of bounded symmetric prices',cover.sum(),len(T),flush=True)
# Mark-specific weights on the five singleton classes, with the two-set level flat or zero. Determine a single price for the full S5 orbit as needed, exact using all 16 complement-pair cells.
Q=np.array([min(s,31-s) for s in range(32)]);Q0=np.eye(16,dtype=int)[Q];orbs=sorted((s for s in range(16)),key=lambda s:(min(s.bit_count(),5-s.bit_count()),s));q=Q0[:,orbs];D=[np.unique(o@q,axis=0)for o in opts];tt=np.ones((len(T),1),dtype=int);seen=set()
# primitive weights (empty, singletons, pairs) with one distinguished singleton, optionally edges incident to it differentiated, small cutouts.

~~~~~~


<a id="item-5718ecfeb511"></a>

### astra_max_plane/five17_marked_cycle.py

~~~~~~py
"""Fix all six edges of a six-cycle in an arbitrary 5D 17-sheet 7-cover. Maximize other 11 to any affine maximal (even additional cuts). Explore with whole D6 and subgroups; every YES verified natively and saved. Numeric NO never used as a proof."""
from five7_cut_frontier import gen
from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
import json,sys,numpy as np
P=Path(__file__).parent;E=tuple((i,(i+1)%6)for i in range(6));E=tuple(tuple(sorted(e))for e in E);full,cuts,H=gen();J={tuple(v):j for j,v in enumerate(H)};fixed=[J[(1,*[int(i in e)for i in range(6)])]for e in E];R=7-full[fixed].sum(axis=0);t=11;per=[p for p in permutations(range(6))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)]
def grouped(aut,pin,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint,linprog
 from scipy.sparse import csc_matrix
 ix={h:i for i,h in enumerate(H)};T=set(range(len(H)));C=[];O=[]
 while T:
  j=min(T);d,*v=H[j];o=sorted({ix[(d,*[v[i]for i in p])]for p in aut});T-=set(o);O.append(o);C.append(full[o].sum(axis=0))
 Z=np.c_[C,[len(q)for q in O]];tar=np.r_[R,t];lo=tar.copy();hi=np.r_[np.full(31,np.inf),t];rng=np.random.default_rng(1918+len(aut));obj=(np.array([sum(len(o)for x in())for o in O]) if False else rng.uniform(-.001,.001,len(O)));w=np.array([len(o)for o in O]);zz=milp(obj,integrality=np.ones(len(O)),bounds=Bounds(0,t//w),constraints=LinearConstraint(csc_matrix(Z.T),lo,hi),options={'threads':1,'time_limit':sec});
 if zz.x is None:return
 x=np.rint(zz.x).astype(int);ids=fixed+[k for n,o in zip(x,O)for _ in range(n)for k in o];assert len(ids)==17 and np.all(full[ids].sum(axis=0)>=7);print('native yes',len(aut),Counter(full[ids].sum(axis=0)),flush=True);(P/'certificate_examples/five17_sixcycle.json').write_text(json.dumps([H[k]for k in ids],separators=(',',':'))+'\n');return True
if __name__=='__main__':
 identity=tuple(range(6));L=[]
 for pp in per:
  S={identity};q=pp
  while q not in S:S.add(q);q=tuple(q[i]for i in pp)
  if S not in L:L.append(S)
 print('6 marked cuts, residual',R.tolist(),'groups',list(map(len,L)),flush=True)
 for g in [set(per)]+sorted(L,key=lambda x:-len(x)):
  if grouped(g,0,float(sys.argv[1])if len(sys.argv)>1 else 6):break

~~~~~~


<a id="item-7b0578223535"></a>

### astra_max_plane/five17_multiresource.py

~~~~~~py
"""A genuine five-dimensional severe sheet is a noncut not contained in any 12-point genuine noncut. In 17 sheets @ multiplicity 7: 2 c - q_severe >= 9 (including nonmaximal original sheets)."""
from functools import cache
from itertools import permutations,combinations
import numpy as np,sys
from pathlib import Path
@cache
def dense():
 X=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);B=[]
 for d,z in [(1,(-1,0,0,1,1,1)),(2,(0,0,1,1,1,1))]:
  for a in set(permutations(z)):B.append(sum(1<<s for s,x in enumerate(X@a==d)if x))
 return X,tuple(B)
@cache
def val(d,z): # 2 if cut, 0 if can be enlarged to dense, -1 otherwise
 if z==tuple([0]*4+[d,d]):return 2
 X,B=dense();hit=sum(1<<s for s,v in enumerate(X@z==d)if v)
 return 0 if any(h&hit==hit for h in B)else -1
if __name__=='__main__':
 from five7_cut_frontier import gen
 A,C,H=gen();size=A.sum(axis=1);X,B=dense();assert len(B)==75 and not np.any(size==9);assert all(v>=0 or  sum(A[i])<=10 for i,(d,*a)in enumerate(H)for v in [val(d,tuple(sorted(a)))]);q=np.array([(-1)**s.bit_count()for s in range(1,32)]);assert set((A[size==10]@q).tolist())=={-10,10}and set((A[(size==12)|(size==16)]@q).tolist())=={0};print('all',len(H),'candidate 5D sheets; intrinsic dense containment and top parity verified')
if __name__=='__main__':
 import json
 f=Path(__file__).resolve().parent.parent/'astra_cube6/small/five_7_17/g102.json';J=json.loads(f.read_text());sol=J['solutions'][0];cut=[sum(1<<(s-1)for s in range(1,32)if(s>>i^s>>j)&1)for i,j in J['cuts']];M={sum(1<<int(i)for i in np.flatnonzero(row)) for row in A[~C.astype(bool)]};assert all(s in M for s in sol)and len(cut)==6 and sum(not any(s&b==s for b in dense()[1])for s in sol)==1;assert min(sum(h>>i&1 for h in cut+sol)for i in range(31))>=7;print('native sharp witness',len(cut),len(sol),min(sum(h>>i&1 for h in cut+sol)for i in range(31)))

~~~~~~


<a id="item-e5dec15873f6"></a>

### astra_max_plane/five17_no_single_lift_replay.py

~~~~~~py
"""Standalone coarse-price verifier for all raw 5D templates under splitting any label. Each source has one scalar free in each of 17 rows. Enumerate 32 off-cut points, price all possible layers of a fixed five-coordinate subset sum. No LP, no 6D/7D catalogue. Shape of prices can be compressed across templates."""
from pathlib import Path
from itertools import permutations
import json,gzip,sys,numpy as np
from collections import Counter
from five17_raw_template_library import P,get0
from five17_single_lift import systems
D=P/'certificate_examples'/'five17_no_single_lift_prices.json.gz'
def run(src=None):
 L,T=systems();Z=np.array([[int(s>>i&1)for i in range(5)]for s in range(32)]);opts=[]
 for d,*a in L:
  v=Z@a[:5];opts.append(np.array([v==s for s in sorted(set(v))],dtype=int));assert np.all(sum(opts[-1])==1)
 if src:
  prices=set();ss=Path(src)
  for k,(s,o)in enumerate(T):
   z=json.load(open(ss/f'case{k:04d}.json'));assert z['st']=='NO'and z['tree'][0]=='p';w=np.zeros(32,dtype=int)
   for j,m in z['tree'][1]:w[j]=m
   w+=w[::-1].copy();g=np.gcd.reduce(w);w//=g;prices.add(tuple(map(int,w)))
  # Greedy set cover over all genuine sources; each price is one 32-vector and can certify many cases.
  S=np.array([s for s,o in T]);tt=np.array(list(prices));hit=np.array([6*sum(w)>np.array([max(X@w)for X in opts])[S].sum(axis=1)for w in tt]);un=np.ones(len(T),dtype=bool);keep=[]
  while any(un):
   j=np.argmax(hit[:,un].sum(axis=1));assert any(hit[j,un]);keep.append(tt[j].tolist());un[hit[j]]=False
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump(keep,f,separators=(',',':'))
 W=np.array(json.load(gzip.open(D,'rt')),dtype=int);assert W.shape[1]==32 and W.min()>=0;S=np.array([s for s,o in T]);gap=np.array([6*sum(w)-np.array([max(X@w)for X in opts])[S].sum(axis=1)for w in W]);assert np.all(gap.max(axis=0)>0);print('PASS: marked S5 orbits',len(T),'labelled',sum(o for t,o in T),'distinct integer prices',len(W),'minimum strict integer gap',gap.max(axis=0).min(),'every real single lift of all 46,080 sources impossible',flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-63bcfa6b7fe2"></a>

### astra_max_plane/five17_one_severe.py

~~~~~~py
"""Raw 5D 17/7/6 exceptional singleton classification via even two-point incidence inversion modulo3, then all lifts modulo6, remaining 10 dense slots, and all sixteen low-Walsh Fourier equations. Keeps native witnesses separately."""
import sys,json
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement as mr
from five17_zero_severe import E,tr,X,pm,B,inv
from five7_cut_frontier import gen
import numpy as np
A,C,H=gen();ch=np.array([(-1)**s.bit_count()for s in range(1,32)]);Z=ch[:,None]*(1-2*X);W=A@Z;t=A@ch;g={}
for i,(den,*d)in enumerate(H):
 if sum(A[i])<12:g.setdefault((den,tuple(sorted(d))),i)
Q=[]
for typ,i in g.items():
 low=A[i];u=7+int(t[i]);e=int(sum(low))-1
 if abs(u)>e or (e-u)%2:continue
 a=(e-u)//2;b=(e+u)//2;sh=(t[i]-W[i])//2;assert np.all(2*sh==t[i]-W[i]);M=np.array(list(mr(tr,a)),dtype=int).reshape(-1,a)if a else np.empty((1,0),dtype=int);D=X[M-1].sum(axis=1,dtype=int)+sh;xx0=D@inv.T%3;extra=b-xx0.sum(axis=1);cnt=Counter();nc=0
 for j in np.flatnonzero((extra>=0)&(extra%3==0)):
  for zz in mr(range(15),int(extra[j]//3)):
   xx=xx0[j]+3*np.bincount(zz,minlength=15);r=B@xx-D[j]
   if any(r%6):continue
   cnt['mod6']+=1;v=-r//6
   if sum(abs(v))>10 or (sum(v)-10)%2:continue
   cnt['slots']+=1;Q.append((int(i),M[j].tolist(),xx.tolist(),v.tolist()))
 print(typ,'size',sum(low),'top',t[i], 'even odd',b,a,dict(cnt),flush=True)
print('surviving actual low orientations and point configurations',len(Q));Path('/tmp/five171.json').write_text(json.dumps(Q,separators=(',',':')))

~~~~~~


<a id="item-7af73638558c"></a>

### astra_max_plane/five17_raw_template_library.py

~~~~~~py
"""Build the complete 46080 raw 5D seventeens, of which the 75+cuts+exception ids occupy a 91-element catalogue. Uses the archived representative 1024, times the full label group, deduplicates before use."""
from itertools import permutations,combinations
from pathlib import Path
from functools import cache
from five7_cut_frontier import gen
import json,gzip,numpy as np
P=Path(__file__).parent
@cache
def get0():
 with gzip.open(P/'certificate_examples/five17_sixcut_templates.json.gz','rt')as f:ts=json.load(f)
 _,_,H=gen();E=list(combinations(range(6),2));C=[(1,*[int(i in e)for i in range(6)])for e in E];A=sorted({(1,*v)for v in permutations((-1,0,0,1,1,1))});DD=sorted({(2,*v)for v in permutations((0,0,1,1,1,1))});L=C+[(3,1,1,1,1,1,1)]+A+DD;D={h:i for i,h in enumerate(L)};base=np.array([sorted([D[H[i]]for i in aa]+[15]+[j for j,x in enumerate(cc)if x])for aa,cc in ts],dtype=np.uint8);xx=set()
 for p in permutations(range(6)):
  tab=np.array([D[(d,*[a[j]for j in p])]for d,*a in L],dtype=np.uint8);z=np.sort(tab[base],axis=1);xx.update(y.tobytes()for y in z)
 y=np.frombuffer(b''.join(sorted(xx)),dtype=np.uint8).reshape(-1,17);assert y.shape==(46080,17);return L,y
if __name__=='__main__':
 x,y=get0();print('native all templates',len(x),y.shape)

~~~~~~


<a id="item-279e68885216"></a>

### astra_max_plane/five17_seven_cut_graphs.py

~~~~~~py
"""Classify marked- or unmarked-simple true cut graphs of 5D 17/7 at c=7, using exact fixed-geometry tests. Negative only after replaying all 98 profile trees; genuine yes evaluated on 31 points. Candidate generator allows multiple edges up to2 and no fewer than 6 distinct, by the five-distinct support theorem."""
from five17_graph_support_catalog import P,F,diagonal
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
import json,subprocess,sys,os
def orbitat(p,s):
 return tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))
def canonical(s):return min(orbitat(p,s)for p in permutations(range(6)))
def graphs():
 orbits=[]
 for k in (6,7):
  t={x for x in combinations(F,k)}
  while t:
   e=min(t);orb={orbitat(p,e)for p in permutations(range(6))};t-=orb
   for a in (e if k==6 else [None]):
    q=canonical(e+(a,))if a else e
    if q not in orbits:orbits.append(q)
 return sorted(orbits)
def run(dr,sec):
 dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);graphs_=graphs();print('7cut isotypes',len(graphs_),Counter(len(set(e))for e in graphs_),flush=True);rr=Counter()
 known={}
 for z in (P.parent/'astra_cube6/small/five_7_17').glob('g*.json'):
  A=json.loads(z.read_text());e=tuple(map(tuple,A['cuts']))
  if len(e)==7 and A['solutions']:known[canonical(e)]=str(z)
 for i,e in enumerate(graphs_):
  dp=dr/f'g{i:03d}';dp.mkdir(exist_ok=True)
  if e in known:(dp/'old-positive').write_text(known[e]);rr['yes']+=1;continue
  if diagonal(e):(dp/'diagonal').write_text('x');rr['diagonal']+=1;continue
  s=','.join(''.join(map(str,b))for b in e);subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+s,dp,str(sec)],stdout=(dp/'log').open('a'));st=Counter(json.load(open(f))['st']for f in dp.glob('case*.json'));tag='yes'if st['yes']else 'open'if st['open']else 'NO';rr[tag]+=1;print(i,s,dict(st),dict(rr),flush=True)
 print('END',dict(rr),flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]))

~~~~~~


<a id="item-8d27d16217b4"></a>

### astra_max_plane/five17_severe_walsh.py

~~~~~~py
"""Complete 15-quartic resonances for the narrow five-dimensional 2c-q band. NO only on absence of any modular resonance. Conditional exact low directions and residual native dense columns can be tested separately."""
from five7_cut_frontier import gen
from itertools import combinations,combinations_with_replacement as mr
from collections import Counter,defaultdict
import numpy as np,sys
A,C,H=gen();iH={tuple(v):j for j,v in enumerate(H)};sz=A.sum(1);X=np.array([[(-1)**((s&b).bit_count())for b in range(1,64)if b.bit_count()==4]for s in range(1,32)],dtype=np.int8);chi=np.array([(-1)**s.bit_count()for s in range(1,32)]);W=A@X;t=A@chi;pw=3**np.arange(15,dtype=np.int64);ev=np.flatnonzero(chi==1);od=np.flatnonzero(chi==-1);pos=np.flatnonzero((sz==10)&(t==10));neg=np.flatnonzero((sz==10)&(t==-10));xs=np.flatnonzero((sz==7)&(t==-5));assert(len(ev),len(od),len(pos),len(neg))==(15,16,6,16);print('exception7',len(xs),flush=True)
def sums(S,Z,n):
 T=np.array(list(mr(range(len(S)),n)),dtype=int).reshape(-1,n)if n else np.empty((1,0),dtype=int);return Z[S[T]].sum(axis=1,dtype=int),S[T]
def target(q,single7):
 # require L_I+sum low10(I) = eh_I-7 mod12; all dense 12/0. Each full ten(I)=2-4b_I.
 if single7:
  E,src=sums(ev,X,2);V=np.repeat(E,len(xs),axis=0)-np.tile(W[xs],(len(E),1)); ee=np.repeat(src,len(xs),axis=0);ll=np.tile(xs,len(E));ng=q-1
 else:
  E,src=sums(od,X,4);V=np.repeat(E,len(ev),axis=0)+np.tile(X[ev],(len(E),1));ee=np.c_[np.repeat(src,len(ev),axis=0),np.tile(ev,len(src))];ll=np.full(len(ee),-1);ng=q
 R=2*ng+7-V;ok=np.all(R%4==0,axis=1);R=R[ok]//4%3;G=defaultdict(list)
 for k,e,l in zip(R@pw,ee[ok],ll[ok]):G[int(k)].append((e,l))
 return G,ng
for q in (3,5,7):
 for single in(0,1):
  T,ng=target(q,single);nb=ng//2;na=ng-nb;D=(2-W)//4;assert np.all((2-W[np.r_[pos,neg]])%4==0);P,pc=sums(pos,D,nb);N,nc=sums(neg,D,na);K=[]
  for pr,pp in zip(P,pc):
   for k,nn in zip((N+pr)%3@pw,nc):
    if int(k)in T:K.append((pp.tolist(),nn.tolist(),T[int(k)]))
  nc=(q+9)//2;nh=17-nc-q;audit=0;hits=0;rem=[]
  for pp,nn,fam in K:
   ll=pp+nn
   for evv,j in fam:
    V0=X[evv].sum(axis=0,dtype=int)-7-W[ll].sum(axis=0,dtype=int)-(W[j]if j>=0 else 0);assert np.all(V0%12==0);v=V0//12;audit+=1
    if abs(v).sum()<=nh and (sum(v)-nh)%2==0:hits+=1;rem.append((ll,evv.tolist(),int(j),v.tolist()))
  print(q,'single7',single,'target classes',len(T),'matching labeled low placements',len(K),'expanded',audit,'fits',hits,'first',rem[:1],flush=True)
  if rem:
   import json
   from pathlib import Path
   Path('/tmp/five17q'+str(q)+'-'+str(single)+'.json').write_text(json.dumps(rem,separators=(',',':')))

~~~~~~


<a id="item-db804a5deaf6"></a>

### astra_max_plane/five17_single_lift.py

~~~~~~py
"""Can *any* raw 5D six-cut 17-plane seven-cover occur as the contraction of an arbitrary real 6D 18-plane seven-cover? A raw full-dimensional trace fixes all but one scalar in each parent. Off the marked cut we need six on 32 labelled Boolean points. Explore complete ratio orbits, prices and/or native upper certificates; skips/timeout do not imply impossibility."""
from pathlib import Path
from itertools import permutations
from collections import Counter
from functools import cache
import json,gzip,sys,time,os
import numpy as np
from five17_raw_template_library import get0,P
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
def systems():
 L,raw=get0();idx={h:i for i,h in enumerate(L)};base={*range(6)};chosen=raw[0]
 # Work with all marked configurations modulo S6: first put the merged block at label 5, then quotient by the other 5 labels.
 W=[]
 for p in permutations(range(5)):
  p=list(p)+[5];W.append(np.array([idx[(d,*[v[j]for j in p])]for d,*v in L],dtype=np.uint8))
 tr=set(a.tobytes()for a in raw);RR=[]
 while tr:
  t=min(tr);v=np.frombuffer(t,dtype=np.uint8);o={np.sort(w[v]).tobytes()for w in W};tr-=o;RR.append((v.tolist(),len(o)))
 assert sum(j for i,j in RR)==46080;return L,RR
def make(L,t):
 a=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);G={};par={}
 for j in t:
  d,*v=L[j];z=a@v[:5];vl=sorted(set(z));G[str(j)]=[(z==k).astype(int).tolist()for k in vl];par[j]=[d-k for k in vl]
 return dict(options=G,profiles=[([] ,[(j,1)for j in t])],layers=[],target=[6]*32),par
def run(dst,sec):
 L,tt=systems();print('all marked orbit reps',len(tt),'lab',sum(s for l,s in tt),flush=True);dst=Path(dst);dst.mkdir(exist_ok=True,parents=True);rr=Counter()
 for j,(t,o)in enumerate(tt):
  J,par=make(L,t);p=dst/f'case{j:04d}.json'
  if p.exists():continue
  z=solve(J,0,time.monotonic()+sec);rr[z['st']]+=1;p.write_text(json.dumps(z,separators=(',',':')))
  if z['st']=='yes':
   P0=[(k,v)for k in t for v in par[k]];S=[[1,0,0,0,0,0,1,1]];orig=[]
   for i,q in z['wit']:
    k,b=P0[i];d,*v=L[k];orig.append(k);S.append([d,*v[:5],b,v[5]-b])
   assert len(S)==18 and sorted(orig)==sorted(t);h=[sum(sum(v[i]for i in range(7)if s>>i&1)==d for d,*v in S)for s in range(1,64)];assert min(h)>=7;print('NATIVE LIFT',j,len(tt),Counter(h),flush=True);(P/'certificate_examples'/'five17_sixcuts_lift_yes.json').write_text(json.dumps(S)+'\n');break
  if j%30==0:print(j,dict(rr),flush=True)
 print('summary',rr,flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]))

~~~~~~


<a id="item-08967540b7f3"></a>

### astra_max_plane/five17_six_support_replay.py

~~~~~~py
"""All realizable six-distinct-edge supports of actual 5D (17,7) optimal covers, even when some cuts repeat. Rebuild labelled geometric inequalities and independently enumerate the layer frequencies. No optimizer in replay. Generation --save <typed output folder> optional."""
from five17_graph_support_catalog import F,recs,diagonal,P
from five17_cycle_support_replay import valid_counts
from five17_cycle_typed import make
from seven19_orbit_proof import test
from itertools import combinations,permutations
from pathlib import Path
from functools import cache
from collections import defaultdict
import json,gzip,sys,numpy as np
EX=(5905,615,921,633,760,1880)
@cache
def allcounts(c):return valid_counts(c)
def norms():
 from five7_cut_frontier import gen
 A,C,H=gen();tt=json.load(gzip.open(P/'certificate_examples'/'five17_sixcut_templates.json.gz','rt'));G=set()
 for _,cc in tt:G.add(sum(1<<i for i,k in enumerate(cc)if k))
 table={sum(1<<j for j in x)for x in combinations(range(15),6)}
 def orbit(g):
  e=[a for i,a in enumerate(F)if g>>i&1];return {sum(1<<F.index(tuple(sorted((p[a],p[b]))))for a,b in e)for p in permutations(range(6))}
 iso=[];hit=[]
 while table:
  g=min(table);o=orbit(g);table-=o;iso.append(g)
  if G&o:hit.append(g)
 assert set(iso)-set(hit)==set(EX),(set(iso)-set(hit))
 return len(iso),len(hit)
def run(src=None):
 n,m=norms();print('all distinct support isotypes',n,'with six-cut native witness',m,flush=True);dest=P/'certificate_examples'/'five17_six_support_prices.json.gz'
 if src:
  src=Path(src);D={}
  for g in EX[:-1]:
   E,R=recs(g);L=[]
   for i,s in enumerate(R):
    if diagonal(E+list(s)):L.append(None);continue
    dr=src/str(g)/f'r{i}';J=json.loads((dr/'geometry.json').read_text());xx=[json.loads((dr/f'case{k:04d}.json').read_text())for k in range(len(J['profiles']))];assert all(x['st']=='NO'for x in xx),(g,i,[(j,x['st'])for j,x in enumerate(xx)if x['st']!='NO']);L.append([x['tree']for x in xx])
   D[str(g)]=L
  with gzip.open(dest,'wt',compresslevel=9)as f:json.dump(D,f,separators=(',',':'))
 D=json.load(gzip.open(dest,'rt'));tot=[0]*4
 for g in EX[:-1]:
  E,R=recs(g);L=D[str(g)];assert len(R)==len(L);sta=[0]*4
  for s,tree in zip(R,L):
   cg=E+list(s);c=len(cg)
   if diagonal(cg):assert tree is None;sta[0]+=1;continue
   assert tree is not None
   J,*_=make(cg);tab=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text())['types'];seen={tuple(sorted((tuple(tab[i]),n)for i,n in p))for e,p in J['profiles']};assert seen==allcounts(c)and len(tree)==len(J['profiles']);sta[1]+=1;sta[2]+=len(tree);sta[3]+=sum(test(J,k,b)for k,b in enumerate(tree))
  tot=[a+b for a,b in zip(tot,sta)];print('support',g,'dimension-obstructed,typed cases,layer-profiles,proof nodes',sta,flush=True)
 print('PASS omitted C6 handled separately, 5 other exclusions',tot,flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

~~~~~~


<a id="item-6ff671d44aae"></a>

### astra_max_plane/five17_sixcut_exactq.py

~~~~~~py
"""Can 17 sheets/7-cover in five dimensions with exactly six true cuts have two severe noncuts? Explicit 15-quartic integer residue and remaining nine dense support slots. No symmetry imposed on the covering; only the first low row is put into canonical coordinates."""
from itertools import combinations,combinations_with_replacement as mr
from collections import defaultdict,Counter
from five7_cut_frontier import gen
import numpy as np
A,C,H=gen();sz=A.sum(1);ch=np.array([(-1)**s.bit_count()for s in range(1,32)]);X=np.array([[(-1)**(s&u).bit_count()for u in range(1,64)if u.bit_count()==4]for s in range(1,32)],dtype=np.int8);ev=np.flatnonzero(ch==1);od=np.flatnonzero(ch==-1);V=A@X;t=A@ch;p12=12**np.arange(15,dtype=np.int64);S=defaultdict(list);K=defaultdict(list)
for i in np.flatnonzero(sz<=10):S[(H[i][0],tuple(sorted(H[i][1:])) )].append(i)
cls=sorted(S)
for j,a in enumerate(cls):
 i=S[a][0]
 for b in cls[j:]:
  I=np.array(S[b]);E=int(sz[i]+sz[I[0]]-13);top=int(7+t[i]+t[I[0]])
  if abs(top)>E or (top+E)%2:continue
  R=7+V[i]+V[I];keys=R%12@p12
  for q,kk in zip(I,keys):K[E,top].append((int(kk),int(i),int(q)))
def sets(Z,n):
 if not n:return np.zeros((1,15),dtype=np.int8)
 R=np.array(list(mr(Z,n)),dtype=np.int8);return np.einsum('ijk->ik',X[R],dtype=np.int8)
total=0;npass=0
for (e,top),rows in sorted(K.items()):
 pp=sets(ev,(e+top)//2);nn=sets(od,(e-top)//2);m=defaultdict(list)
 for k,i,q in rows:m[k].append((i,q))
 mm=0;ss=0
 for h in nn:
  E=pp+h;w=(E%12)@p12
  for j,k in enumerate(w):
   if int(k)not in m:continue
   for i,q in m[int(k)]:
    z=(E[j]-7-V[i]-V[q])//12;mm+=1
    if sum(abs(z))<=9 and (sum(z)-9)%2==0:
     ss+=1
     if n_pass:=not(npass+ss-1):print('first possible',e,top,i,q,E[j].tolist(),z.tolist(),flush=True)
 print('E/top',e,top,'lowpairs',len(rows),'excess',len(pp)*len(nn),'quartic',mm,'nine-slot',ss,flush=True);total+=mm;npass+=ss
print('TOTAL quartic',total,'final nine-slot',npass,flush=True)

~~~~~~


<a id="item-6cdb8e2f4343"></a>

### astra_max_plane/five17_sixcut_templates.py

~~~~~~py
"""Recover ALL normalized 5D 17-at-7 true-six-cut systems from the single orbit of quartic excesses (no invariance of the cover assumed). Uses only integer arithmetic. Determine every cut multiplicity by quadratic Fourier and separately check every point for each surviving labeled realization."""
from five17_zero_severe import E,X,pm
from five7_cut_frontier import gen
from itertools import permutations,product
from collections import Counter
from pathlib import Path
import numpy as np,json,sys
A,C,H=gen();jH={tuple(v):i for i,v in enumerate(H)};Y=1-2*X;Z=A@Y;fp=Path(sys.argv[1])if len(sys.argv)>1 else Path('/tmp/five171.json');R=json.loads(fp.read_text());assert len(R)==45;lo,odd,z,df=R[0];pts=odd+[pm[i]for i,n in enumerate(z)for t in range(n)];target=np.full(31,7,dtype=int)+np.bincount(np.array(pts)-1,minlength=31);B0=7-np.sum(Y[np.array(pts)-1],axis=0)+Z[lo];Q=[];OP=[]
for j,x in enumerate(df):
 if not x:continue
 assert x==-1;T=set(range(6))-set(E[j]);vs=[]
 for u in T:vs.append(jH[(1,*[(-1 if i==u else 1)if i in T else 0 for i in range(6)])]);
 Q.append(Z[vs]);OP.append(vs)
assert len(Q)==10;Q=np.array(Q);OP=np.array(OP);pi=np.array(list(product(range(4),repeat=5)));aa=Q[np.arange(5),pi].sum(axis=1);bb=Q[5+np.arange(5),pi].sum(axis=1);cut=[jH[(1,*[int(i in t)for i in range(6)])]for t in E];count=0;gr=Counter();rr=[]
for j,v in enumerate(aa):
 w=B0+v+bb;isok=np.all((w>=0)&(w%16==0),axis=1)
 for p in np.flatnonzero(isok):
  cv=w[p]//16;ind=OP[np.arange(10),np.r_[pi[j],pi[p]]];ids=ind.tolist()+[lo]+np.repeat(cut,cv).tolist();assert sum(cv)==6 and len(ids)==17 and np.array_equal(A[ids].sum(axis=0),target);rr.append([list(map(int,ind)),cv.tolist()]);gr[tuple(sorted((int(c)for c in cv if c),reverse=True))]+=1;count+=1
# All excesses relabel to the first; explicit verification using native folded masks.
def permpts(p):
 def a(x):
  v=sum(1<<p[i]for i in range(6)if x>>i&1);return min(v,63^v)
 return tuple(sorted(a(x)for x in pts))
P={permpts(p)for p in permutations(range(6))};assert P=={tuple(sorted(od+[pm[i]for i,n in enumerate(xx)for _ in range(n)]))for _,od,xx,_ in R};print('45 labelled excess configurations form a single S6 orbit; complete normalized templates per excess',count,'total',45*count,'cut multiplicity partitions',gr,flush=True);Path('/tmp/five17-sixcut-templates.json').write_text(json.dumps(rr,separators=(',',':')))

~~~~~~


<a id="item-fb7c2a9a3740"></a>

### astra_max_plane/five17_split_fractional_frontier.py

~~~~~~py
"""Exact optimal *fractional* off-cut service achievable by any source 5D17/7/6cut template; disjoint 16 complement classes. Each rational primal and dual independently multiplied back; numerical search used only to propose the rationals. Output full family price certificate and a maximizing primitive source/mix."""
from five17_single_lift import systems
from five17_raw_template_library import P
from scipy.optimize import linprog
from fractions import Fraction as Q
from math import lcm
from collections import Counter
from pathlib import Path
import json,gzip,numpy as np,sys
def arrays():
 L,T=systems();Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);a=[]
 for d,*v in L:
  z=Z@v[:5];u=np.stack([z==s for s in sorted(set(z))]).astype(int);h=u[:,:16]+u[:,16:][:,::-1];a.append(np.unique(h,axis=0))
 return L,T,a
def rat(x):
 t=[Q(float(max(0,j))).limit_denominator(300000)for j in x];d=lcm(*(q.denominator for q in t));return np.array([int(q*d)for q in t],dtype=np.int64),d
def run():
 L,T,A=arrays();W=[];counts=Counter();best=None;winners=[]
 for k,(t,o)in enumerate(T):
  aq=[A[j]for j in t];V=np.vstack(aq);n=len(V);ix=np.repeat(np.arange(17),[len(a)for a in aq]);G=np.eye(17,dtype=int)[ix].T
  z=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[-V.T,np.ones(16)],b_ub=np.zeros(16),A_eq=np.c_[G,np.zeros(17)],b_eq=np.ones(17),bounds=(0,None),options={'threads':1})
  assert z.success;x,dx=rat(z.x[:-1]);p,dp=rat(-z.ineqlin.marginals);assert np.all(G@x==dx)and sum(p)==dp and min(x)>=0 and min(p)>=0
  lo=Q(int((V.T@x).min()),2*dx);hi=Q(sum(int((a@p).max())for a in aq),2*dp);assert lo==hi;(W if True else []).append([int(y)for y in p]);counts[str(lo)]+=1
  if best is None or lo>best:best=lo;wins=[k];rec=[int(k),int(dx),list(map(int,x)),list(map(int,p))]
  elif lo==best:wins.append(k)
 print('exact extrema',min(Q(s)for s in counts),best,'classes at best',len(wins),wins,'spectrum length',len(counts),flush=True)
 # Compress the global upper only; not all the individually optimal prices are necessary.
 U=np.array(sorted(set(tuple(w)for w in W)),dtype=np.int64);R=np.array([t for t,o in T]);xs=np.stack([np.max(a@U.T,axis=0)for a in A]);on=xs[R].sum(axis=1)*best.denominator<=2*best.numerator*U.sum(axis=1);rem=np.ones(len(T),dtype=bool);keep=[]
 while rem.any():
  j=np.argmax(on[rem].sum(axis=0));assert on[rem,j].any();rem&=~on[:,j];keep.append(U[j].tolist())
 out=[str(best),keep,rec,dict(counts)];withfile=P/'certificate_examples'/'five17_split_fractional_threshold.json.gz'
 with gzip.open(withfile,'wt',compresslevel=9)as f:json.dump(out,f,separators=(',',':'))
 print('global upper dictionary',len(keep),'exact primal archived',flush=True)
if __name__=='__main__':run()

~~~~~~


<a id="item-88b306560842"></a>

### astra_max_plane/five17_symmetries.py

~~~~~~py
from five17_raw_template_library import get0
from itertools import permutations
from collections import Counter
import numpy as np
L,R=get0();idx={h:j for j,h in enumerate(L)};Q=[]
for p in permutations(range(6)):Q.append(np.array([idx[(d,*[a[j]for j in p])]for d,*a in L],dtype=np.uint8))
T=set(a.tobytes()for a in R);st=Counter()
while T:
 s=np.frombuffer(min(T),dtype=np.uint8);o={np.sort(q[s]).tobytes()for q in Q};T-=o;st[720//len(o)]+=1
print('unmarked isomorphism classes',sum(st.values()),'by stabilizer',st)

~~~~~~


<a id="item-5169e81ae431"></a>

### astra_max_plane/five17_zero_severe.py

~~~~~~py
"""Five-dimensional 17-sheet seven-cover with six true cuts and all eleven remaining sheets extendible to dense: exact Schur-complement mod-3 even-excess inversion and signed quartic slot count."""
from itertools import combinations,combinations_with_replacement as mr
from collections import Counter
import numpy as np
from five7_cut_frontier import gen
from pathlib import Path
import json
E=list(combinations(range(6),2));tr=[s for s in range(1,32)if s.bit_count()%2];X=np.array([[(s>>i^s>>j)&1 for i,j in E]for s in range(1,32)],dtype=int);pm=[min((1<<i)|(1<<j),63^((1<<i)|(1<<j)))for i,j in E];B=X[np.array(pm)-1].T;G=np.c_[B,np.eye(15,dtype=int)]%3
for j in range(15):
 i=next(i for i in range(j,15)if G[i,j]);G[[i,j]]=G[[j,i]];G[j]=G[j]*G[j,j]%3;y=G[:,j].copy();y[j]=0;G=(G-y[:,None]*G[j])%3
inv=G[:,15:];assert np.array_equal(inv@B%3,np.eye(15))
def gen():
 c=Counter();P=[]
 for aa in mr(tr,2):
  z=X[np.array(aa)-1].sum(0);x0=inv@z%3;left=9-int(x0.sum())
  if left<0 or left%3:continue
  for xx in mr(range(15),left//3):
   x=x0+3*np.bincount(list(xx),minlength=15);d=B@x-z
   if any(d%6):continue
   c['mod6']+=1;v=-d//6;
   if sum(abs(v))>11 or (sum(v)-11)%2:continue
   c['fits']+=1;P.append((aa,x.tolist(),v.tolist()))
 return c,P
if __name__=='__main__':
 c,P=gen();print(c,'first',P[:1]);Path('/tmp/five170.json').write_text(json.dumps(P,separators=(',',':')))

~~~~~~


<a id="item-98f0888ae18f"></a>

### astra_max_plane/five18_two_terminal.py

~~~~~~py
"""Fourier feasibility of exactly two genuine cut rows in 5D 18-sheet sevenfold cover. Enumeration includes all actual real columns through maximal-noncut-or-wedge enlargement, not just unit normals; high-pass leaves still do NOT establish a geometric solution."""
from five7_cut_frontier import *
from itertools import combinations_with_replacement as ct
from collections import defaultdict
def run():
 A,C,H=gen();r=range(1,32);sig=np.array([[(1,-1)[(s&f).bit_count()%2]for f in range(64)if f.bit_count()==4]for s in r],dtype='int16');pp=np.array([1-2*(s.bit_count()%2)for s in r]);hp=A@pp;sz=A.sum(axis=1);orb={tuple([d,*sorted(v)]):i for i,(d,*v)in enumerate(H)if sum(A[i])<12};types=sorted(set((12-int(sz[i]),int(hp[i]))for i in orb.values()));profiles=[]
 def go(ids,last,fee,hh):
  if abs(7+hh)<=7-fee:profiles.append(tuple(ids))
  for j in range(last,len(types)):
   a,b=types[j]
   if a+fee<=7:go(ids+[j],j,fee+a,hh+b)
 go([],0,0,0);profiles=[[types[j] for j in t]for t in profiles];print('residual feasible low-type lists',profiles,flush=True)
 assert all(len(v)<=1 for v in profiles)
 def cand(E,s6):
  from itertools import product,islice
  b=(E+s6)//2;nn=E-b
  if 2*b!=E+s6 or not 0<=b<=E:return
  get=iter(product(ct(np.flatnonzero(pp==1),b),ct(np.flatnonzero(pp<0),nn)))
  while True:
   z=list(islice(get,700))
   if not z:return
   ix=np.array([j+k for j,k in z],dtype='uint8').reshape(-1,E);yield sig[ix].sum(axis=1),ix
 total=0;examples=[]
 for t in profiles:
  if t:
   (loss,h),=t;I=sorted({i for v,i in orb.items()if sz[i]==12-loss and hp[i]==h})
  else:
   # 7 extra even pairs, sum of their 15 quartic characters -7; baseline 15*7=105, difference -112 not divisible by 12.
   assert all(sig[i].sum()==-1 for i in np.flatnonzero(pp==1)) and (-7-15*7)%12!=0;print('all dense: strict total fourth residue',flush=True);continue
  E=7-loss
  for j in I:
   eh=A[j]@sig;m=15;fi=pa=0
   for Y,ix in cand(E,7+h):
    d=Y-7-eh;ok=np.all(d%12==0,axis=1);dd=d[ok]//12;ii=ix[ok];z=dd.sum(axis=1)+m;cc=(z%2==0)&((z//2)>=np.maximum(dd,0).sum(axis=1))&(z//2<=m)
    for nn in np.flatnonzero(cc):examples.append((j,ii[nn].tolist(),int(z[nn]//2),dd[nn].tolist()))
    total+=int(cc.sum());pa+=int(cc.sum());fi+=len(dd)
   print('profile',t,'representative',j,'fine',fi,'count-and-positivity',pa,flush=True)
 assert total==0;print('PASS total genuine high systems',total,flush=True)

if __name__=='__main__':run()

~~~~~~


<a id="item-9867a674979a"></a>

### astra_max_plane/five7_cut_frontier.py

~~~~~~py
"""Native 31-point search for 5D k=7 fixed cut budget. Negative numerical results remain non-results, lower certificate for c=1 purely highest parity. Each positive record stores integer hyperplane equations."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import numpy as np,json,sys
P=Path(__file__).parent;F=range(1,32);Y=np.array([[(s>>i)&1 for i in range(6)]for s in F]);Z=Path(__file__).parent.parent/'astra_clifton4/real_orbits5.tsv'
def gen():
 N={}
 for line in Z.read_text().splitlines():
  d,*m=map(int,line.split());a=m[:-1];aug=tuple(sorted(a+[2*d-sum(a)]));N[d,aug]=1
 N[(2,(0,0,0,1,1,2))]=1
 A=[];H=[];C=[]
 for (d,c)in N:
  for v in sorted(set(permutations(c))):
   a=Y@v==d;A.append(a);C.append(sum(a)==16);H.append((d,*v))
 return np.array(A,dtype=int),np.array(C,dtype=int),H
def make(m,cs,sec):
 from scipy.optimize import milp,Bounds,LinearConstraint
 from scipy.sparse import csc_matrix
 A,C,H=gen();hf=np.array([1 if s.bit_count()%2==0 else -1 for s in F]);sw=A@hf
 print('cardinal / top parity classes', {k:sorted(set(sw[A.sum(axis=1)==k].tolist()))for k in [9,10,12,16]},flush=True);assert set(sw[A.sum(axis=1)==12])=={0}and set(sw[A.sum(axis=1)==10])=={10,-10}and not any(A.sum(axis=1)==9)
 for c in cs:
  u=12*m+4*c-217;ix=np.flatnonzero((C==1)|((12-A.sum(axis=1))<=u))
  # Start only dense/one paid row and canonical cuts C2 representative. Two-edge cut graphs disjoint, adjacent, or doubled. Do not use failure as a proof.
  cuts=np.where(C)[0];E=[tuple(i for i,q in enumerate(H[j][1:])if q)for j in cuts];tests=[None]
  if c==2:tests=[[(0,1),(0,1)],[(0,1),(0,2)],[(0,1),(2,3)]]
  for ed in tests:
   if ed is not None:
    fix=[cuts[E.index(z)]for z in ed];ii=ix[C[ix]==0];r=7-A[fix].sum(axis=0);sub=A[ii];D=np.vstack([sub.T,np.ones(len(ii))]);lo=np.r_[r,m-c];hi=np.r_[np.full(31,np.inf),m-c]
   else:
    ii=ix;fix=[];sub=A[ii];D=np.vstack([sub.T,np.ones(len(ii)),C[ii]]);lo=np.r_[[7]*31,m,c];hi=np.r_[np.full(31,np.inf),m,c]
   z=milp(np.zeros(len(ii)),integrality=np.ones(len(ii)),bounds=Bounds(0,m),constraints=LinearConstraint(csc_matrix(D),lo,hi),options={'time_limit':sec,'threads':1,'mip_rel_gap':0})
   if z.x is not None:
    v=np.rint(z.x).astype(int);ids=fix+[int(h)for h,b in zip(ii,v)for _ in range(b)];assert len(ids)==m and C[ids].sum()==c and min(A[ids].sum(axis=0))>=7
    out=P/'certificate_examples'/f'five7_m{m}_c{c}.json';out.write_text(json.dumps([H[j]for j in ids],separators=(',',':'))+'\n');print('YES',m,c,ed,flush=True);return
   print('open',m,c,ed,flush=True)
if __name__=='__main__':make(int(sys.argv[1]),map(int,sys.argv[3:]),float(sys.argv[2]))

~~~~~~


<a id="item-e04950743097"></a>

### astra_max_plane/five_centered_checkpoint_rank.py

~~~~~~py
"""File-backed exact GF(p) pivoting, a restartable alternative to in-memory 79/154 rank.
At each pass source is untouched. A complete smaller Schur complement becomes the
next source atomically; killing process in the middle can therefore lose ≤1 panel.
Inputs passed as k,D,p,ns,per,block,numpanels,path. Scratch must be unique per input."""
from pathlib import Path
import json,os,sys,time,resource
import numpy as np
from five_centered_even_blocks import make
def save(p,z):
 q=p.with_suffix('.next');q.write_text(json.dumps(z));os.replace(q,p)
def runner(k,D,p,ns,per,budget,steps,w):
 W=Path(w);W.mkdir(parents=True,exist_ok=True);meta=W/'state.json';params=[k,D,p,ns,per]
 if not meta.exists():
  part=W/'initial.working';m,n=make(*params,disk_file=part);src=W/'r0.bin';os.replace(part,src)
  save(meta,dict(params=params,m=m,n=n,startn=n,done=0,src=src.name))
 Q=json.loads(meta.read_text());assert Q['params']==params
 for it in range(steps):
  m,n,o=Q['m'],Q['n'],Q['done'];assert m>=n
  if n==0:return True
  b=min(budget,n);assert b*(p-1)**2+p<2**24;src=W/Q['src'];assert src.stat().st_size==m*n
  t=time.monotonic();f=open(src,'rb',buffering=2*1024*1024)
  count=lambda m,n,f:np.frombuffer(f.read(m*n),np.uint8).reshape((m,n))
  # Read at most 96 input rows at a time, keep only first b columns.
  P=np.empty((m,b),np.int32)
  for lo in range(0,m,96):
   hi=min(m,lo+96);P[lo:hi]=count(hi-lo,n,f)[:,:b]
  ix=np.arange(m,dtype=np.int32)
  for j in range(b):
   nz=np.flatnonzero(P[j:,j])
   if not len(nz):print('RANK DEFICIENCY AT',o+j,flush=True);return False
   q=int(nz[0])+j
   if q!=j:P[[j,q]]=P[[q,j]];ix[[j,q]]=ix[[q,j]]
   iv=pow(int(P[j,j]),-1,p);lead=(P[j,j:]*iv)%p
   for lo in range(j+1,m,512):
    hi=min(m,lo+512);sl=P[lo:hi,j:]
    sl[:]=(sl-sl[:,0,None]*lead)%p
  piv=ix[:b].copy();del P
  if n==b:
   Q.update(n=0,m=m-b,done=o+b,src=src.name);save(meta,Q)
   print(k,D,p,'FULL exact rank',o+b,'rows before final',m,'secs',round(time.monotonic()-t,2),flush=True);return True
  cut=np.ones(m,dtype=bool);cut[piv]=False
  Top=np.empty((b,n),np.uint8)
  for j,z in enumerate(piv):f.seek(int(z)*n);Top[j]=np.frombuffer(f.read(n),np.uint8)
  PP=Top[:,:b].astype(np.int32);I=np.eye(b,dtype=np.int32);E=I.copy()
  for j in range(b):
   q=j+int(np.flatnonzero(PP[j:,j])[0])
   if q!=j:PP[[q,j]]=PP[[j,q]];I[[q,j]]=I[[j,q]]
   inv=pow(int(PP[j,j]),-1,p);PP[j]=PP[j]*inv%p;I[j]=I[j]*inv%p
   v=PP[:,j].copy();v[j]=0;PP=(PP-v[:,None]*PP[j])%p;I=(I-v[:,None]*I[j])%p
  assert np.array_equal(PP,E)
  I=I.astype(np.float32);U=Top[:,b:].astype(np.float32);del Top;f.seek(0)
  dst=W/f'r{o+b}.bin';part=W/'panel.working'
  with open(part,'wb',buffering=2*1024*1024) as out:
   for lo in range(0,m,80):
    hi=min(m,lo+80);row=count(hi-lo,n,f)[cut[lo:hi]]
    if not len(row):continue
    L=((row[:,:b].astype(np.float32)@I).astype(np.int32)%p).astype(np.float32)
    V=(L@U).astype(np.int32);V-=row[:,b:];np.negative(V,out=V);np.remainder(V,p,out=V);out.write(V.astype(np.uint8).tobytes())
  f.close();assert part.stat().st_size==(m-b)*(n-b);os.replace(part,dst)
  # Keep input until complete output + metadata are present. Only self-generated stage files.
  old=src;Q.update(n=n-b,m=m-b,done=o+b,src=dst.name);save(meta,Q);old.unlink()
  print('persisted',Q['done'],'of',Q['startn'],'new shape',Q['m'],Q['n'],'seconds',round(time.monotonic()-t,2),'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return None
if __name__=='__main__':
 v=runner(*map(int,sys.argv[1:8]),sys.argv[8]);sys.exit(1 if v is False else 0)

~~~~~~


<a id="item-4f0dd8070343"></a>

### astra_max_plane/five_centered_even_blocks.py

~~~~~~py
"""Centered PROJECTIVE sign-square slice. A fifth-root choice is not singled out.
Use the trivial block of the parity D (empty set or all five) as unknown, and
remove its known degree cutoff. All remaining Walsh blocks are 2- or 4-label subsets.
"""
from itertools import combinations
from math import comb
import sys,time,random,resource
import numpy as np
from four_catalan_third import compact_full
def make(k,D,p,ns,per,seed=1087824,disk_file=None):
 L=k-1;even=D%2==0;cap=min(L,D//2 if even else (D-5)//2)
 assert p>k and p<256 and p%2 and p%5 and all(p%d for d in range(2,int(p**.5)+1))
 if cap<0:raise ValueError('empty white jet')
 sh=[]
 for a in range(1+cap//2):
  for b in range(1+(cap-2*a)//3):
   for c in range(1+(cap-2*a-3*b)//4):
    for d in range(1+(cap-2*a-3*b-4*c)//5):sh.append((a,b,c,d))
 sh.sort(key=lambda v:(sum(i*a for i,a in zip((2,3,4,5),v)),v))
 sh=np.array(sh,dtype=np.int32);wt=sh@np.array([2,3,4,5],dtype=np.int32);w=np.arange(cap+1)
 idx={l:np.where(w<=l,l-w,k)for l in range(max(0,D//2-4),k)}
 needs=[]
 for m in (2,4):
  cutoff=(D-m)//2 if even else (D-5+m)//2
  for S in combinations(range(5),m):
   mask=sum(1<<i for i in S)
   needs.extend((mask,l)for l in range(max(0,cutoff+1),k))
 per=per or len(needs);assert 0<per<=len(needs)
 shape=(ns*per,len(sh));mat=np.empty(shape,dtype=np.uint8) if disk_file is None else None; stream=open(disk_file,'wb',buffering=1024*1024) if disk_file is not None else None; rng=random.Random(seed);choose=random.Random(seed+128)
 # (1-4t)^(-1/2) coefficients binomial(2j,j); +(1/2) coefficients -2 Catalan(j-1).
 coeff=np.array([1]+[(comb(2*j,j)if even else -2*(comb(2*j-2,j-1)//j))%p for j in range(1,k)],dtype=np.int32)
 print('white-capped centered all-five chart: k,D,p,cap,dirs,rows/dir,available,size,max-shell',k,D,p,cap,ns,per,len(needs),shape,np.bincount(wt).max(),flush=True)
 jrow=0
 for rep in range(ns):
  v=[rng.randrange(p)for _ in range(4)];v.append(-sum(v)%p);E=[1]+[0]*5
  for t in v:
   for i in reversed(range(1,6)):E[i]=(E[i]+t*E[i-1])%p
  assert E[1]==0
  val=np.ones(len(sh),dtype=np.int32)
  for i,e in enumerate(E[2:]):
   val=val*np.array([pow(e,t,p)for t in range(1+cap//(2+i))],dtype=np.int32)[sh[:,i]]%p
  H={0:np.array([int(i==0)for i in range(k)]+[0],dtype=np.int32)}
  base=[coeff*np.array([pow(t,i,p)for i in range(k)],dtype=np.int32)%p for t in v]
  def h(s):
   if s not in H:
    bit=s&-s;H[s]=np.append(np.convolve(h(s^bit)[:k],base[bit.bit_length()-1])[:k]%p,np.int32(0))
   return H[s]
  for s,l in (needs if per==len(needs) else choose.sample(needs,per)):
   row=(val*h(s)[idx[l][wt]]%p).astype(np.uint8)
   if stream is None:mat[jrow]=row
   else:stream.write(row.tobytes())
   jrow+=1
 assert shape[0]==jrow
 if stream is not None:stream.close();return shape
 return mat
def run(k,D,p,ns,per,seed=1087824):
 t=time.monotonic();A=make(k,D,p,ns,per,seed);print('generated seconds',round(time.monotonic()-t,2),flush=True)
 ok,r=compact_full(A,p)
 print('k,D,p',k,D,p,'full minor',ok,r,'time',round(time.monotonic()-t,2),'rss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return ok,r
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-49368ec1dc71"></a>

### astra_max_plane/five_centered_kernel.py

~~~~~~py
"""File-backed exact GF(p) pivoting, a restartable alternative to in-memory 79/154 rank.
At each pass source is untouched. A complete smaller Schur complement becomes the
next source atomically; killing process in the middle can therefore lose ≤1 panel.
Inputs passed as k,D,p,ns,per,block,numpanels,path. Scratch must be unique per input."""
from pathlib import Path
import json,os,sys,time,resource
import numpy as np
from five_centered_even_blocks import make
def tail_kernel(A,p):
 R=A.copy().astype(np.int32);i=0;pv=[];free=[]
 for j in range(R.shape[1]):
  nz=np.flatnonzero(R[i:,j]);
  if not len(nz):free.append(j);continue
  k=i+int(nz[0]);R[[i,k]]=R[[k,i]]; R[i]=R[i]*pow(int(R[i,j]),-1,p)%p;v=R[:,j].copy();v[i]=0;R=(R-v[:,None]*R[i])%p;pv.append(j);i+=1
 B=np.zeros((R.shape[1],len(free)),dtype=np.int32);B[free]=np.eye(len(free),dtype=np.int32);B[pv]=-R[:i,free]%p;assert np.all((A.astype(np.int64)@B)%p==0);return B,pv,free
def save(p,z):
 q=p.with_suffix('.next');q.write_text(json.dumps(z));os.replace(q,p)
def runner(k,D,p,ns,per,budget,steps,w):
 W=Path(w);W.mkdir(parents=True,exist_ok=True);meta=W/'state.json';params=[k,D,p,ns,per]
 if not meta.exists():
  part=W/'initial.working';m,n=make(*params,seed=2834671,disk_file=part)
  # Protect the constant functional explicitly; keep new column order 1,..,n-1,0.
  MM=np.memmap(part,mode='r+',dtype=np.uint8,shape=(m,n))
  for i in range(0,m,96):
   block=MM[i:i+96].copy();MM[i:i+96,:-1]=block[:,1:];MM[i:i+96,-1]=block[:,0]
  MM.flush();del MM;src=W/'r0.bin';os.replace(part,src)
  save(meta,dict(params=params,m=m,n=n,startn=n,done=0,src=src.name))
 Q=json.loads(meta.read_text());assert Q['params']==params
 for it in range(steps):
  m,n,o=Q['m'],Q['n'],Q['done'];assert m>=n
  if n==0:return True
  if n<=512:
   rr=np.fromfile(W/Q['src'],np.uint8).reshape(m,n);B,pv,free=tail_kernel(rr,p)
   print('terminal total rank',o+len(pv),'nullity',len(free),'constant pivot',n-1 in pv,'nonzero white?',bool(np.any(B[-1,:])),flush=True)
   while o:
    prev=max(j for j in range(o) if (W/f'basis{j}.bin').exists());w=o-prev
    P=np.fromfile(W/f'basis{prev}.bin',np.uint8).reshape(w,len(B));N=np.empty((w,B.shape[1]),np.int32)
    for l in range(0,w,64): N[l:l+64]=(-P[l:l+64].astype(np.int64)@B.astype(np.int64))%p
    B=np.vstack([N,B]);o=prev
   B=np.vstack([B[-1],B[:-1]]);np.save(W/'raw_kernel.npy',B.astype(np.uint8));print('raw first rows nonzero indices',np.where(np.any(B,axis=1))[0][:10],flush=True)
   if len(free):
    V=make(k,D,p,128,0,seed=9827451).astype(np.int32)  # eliminate spurious sampled kernels on extra held-out directions
    chunks=[V[:,i:i+256]@B[i:i+256] for i in range(0,len(B),256)]
    C=sum(ch.astype(np.int64) for ch in chunks)%p;K,_,ff=tail_kernel(C,p);U=(B.astype(np.int64)@K)%p
    print('all available extra rows on each of 128 new directions: residual rank',len(free)-len(ff),'new nullity',len(ff),'nonzero white?',bool(np.any(U[0,:])),flush=True);np.save(W/'cross_kernel.npy',U.astype(np.uint8))
   return not len(free)
  b=min(budget,n);assert b*(p-1)**2+p<2**24;src=W/Q['src'];assert src.stat().st_size==m*n
  t=time.monotonic();f=open(src,'rb',buffering=2*1024*1024)
  count=lambda m,n,f:np.frombuffer(f.read(m*n),np.uint8).reshape((m,n))
  # Read at most 96 input rows at a time, keep only first b columns.
  P=np.empty((m,b),np.int32)
  for lo in range(0,m,96):
   hi=min(m,lo+96);P[lo:hi]=count(hi-lo,n,f)[:,:b]
  ix=np.arange(m,dtype=np.int32)
  for j in range(b):
   nz=np.flatnonzero(P[j:,j])
   if not len(nz):print('RANK DEFICIENCY AT',o+j,flush=True);return False
   q=int(nz[0])+j
   if q!=j:P[[j,q]]=P[[q,j]];ix[[j,q]]=ix[[q,j]]
   iv=pow(int(P[j,j]),-1,p);lead=(P[j,j:]*iv)%p
   for lo in range(j+1,m,512):
    hi=min(m,lo+512);sl=P[lo:hi,j:]
    sl[:]=(sl-sl[:,0,None]*lead)%p
  piv=ix[:b].copy();del P
  if n==b:
   Q.update(n=0,m=m-b,done=o+b,src=src.name);save(meta,Q)
   print(k,D,p,'FULL exact rank',o+b,'rows before final',m,'secs',round(time.monotonic()-t,2),flush=True);return True
  cut=np.ones(m,dtype=bool);cut[piv]=False
  Top=np.empty((b,n),np.uint8)
  for j,z in enumerate(piv):f.seek(int(z)*n);Top[j]=np.frombuffer(f.read(n),np.uint8)
  PP=Top[:,:b].astype(np.int32);I=np.eye(b,dtype=np.int32);E=I.copy()
  for j in range(b):
   q=j+int(np.flatnonzero(PP[j:,j])[0])
   if q!=j:PP[[q,j]]=PP[[j,q]];I[[q,j]]=I[[j,q]]
   inv=pow(int(PP[j,j]),-1,p);PP[j]=PP[j]*inv%p;I[j]=I[j]*inv%p
   v=PP[:,j].copy();v[j]=0;PP=(PP-v[:,None]*PP[j])%p;I=(I-v[:,None]*I[j])%p
  assert np.array_equal(PP,E)
  I=I.astype(np.float32);U=Top[:,b:].astype(np.float32);del Top;f.seek(0)
  rel=((I@U).astype(np.int32)%p).astype(np.uint8);rel.tofile(W/f'basis{o}.bin');del rel
  dst=W/f'r{o+b}.bin';part=W/'panel.working'
  with open(part,'wb',buffering=2*1024*1024) as out:
   for lo in range(0,m,80):
    hi=min(m,lo+80);row=count(hi-lo,n,f)[cut[lo:hi]]
    if not len(row):continue
    L=((row[:,:b].astype(np.float32)@I).astype(np.int32)%p).astype(np.float32)
    V=(L@U).astype(np.int32);V-=row[:,b:];np.negative(V,out=V);np.remainder(V,p,out=V);out.write(V.astype(np.uint8).tobytes())
  f.close();assert part.stat().st_size==(m-b)*(n-b);os.replace(part,dst)
  # Keep input until complete output + metadata are present. Only self-generated stage files.
  old=src;Q.update(n=n-b,m=m-b,done=o+b,src=dst.name);save(meta,Q);old.unlink()
  print('persisted',Q['done'],'of',Q['startn'],'new shape',Q['m'],Q['n'],'seconds',round(time.monotonic()-t,2),'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return None
if __name__=='__main__':
 v=runner(*map(int,sys.argv[1:8]),sys.argv[8]);sys.exit(1 if v is False else 0)

~~~~~~


<a id="item-1b37a14ec25e"></a>

### astra_max_plane/five_centered_low_peak.py

~~~~~~py
"""Same modular block eliminator, recut into uint8 matrix + small two-dimensional float32 stripes. All accumulator sums < 2^24."""
import numpy as np,time,resource,sys
from five_centered_even_blocks import make
def low_peak_full(A,p,blk=96):
 m,n=A.shape; assert A.dtype==np.uint8 and p<256 and blk*(p-1)**2+p <2**24
 for o in range(0,n,blk):
  b=min(blk,n-o);P=A[o:,o:o+b].astype(np.int32);nrows=len(P)
  if nrows<b:return False,o
  for j in range(b):
   nz=np.flatnonzero(P[j:,j])
   if not len(nz):return False,o+j
   z=j+int(nz[0])
   if z!=j:P[[z,j]]=P[[j,z]];A[[o+j,o+z],o:]=A[[o+z,o+j],o:]
   P[j]=P[j]*pow(int(P[j,j]),-1,p)%p
   P[j+1:] = (P[j+1:]-P[j+1:,j,None]*P[j])%p
  if o+b==n:return True,n
  PP=A[o:o+b,o:o+b].astype(np.int32);iv=np.eye(b,dtype=np.int32)
  for j in range(b):
   z=j+int(np.flatnonzero(PP[j:,j])[0])
   if z!=j:PP[[j,z]]=PP[[z,j]];iv[[j,z]]=iv[[z,j]]
   u=pow(int(PP[j,j]),-1,p);PP[j]=PP[j]*u%p;iv[j]=iv[j]*u%p
   t=PP[:,j].copy();t[j]=0;PP=(PP-t[:,None]*PP[j])%p;iv=(iv-t[:,None]*iv[j])%p
  assert np.array_equal(PP,np.eye(b,dtype=np.int32))
  iv=iv.astype(np.float32);top=A[o:o+b,o+b:].astype(np.float32)
  for s in range(o+b,m,128):
   e=min(s+128,m);L=((A[s:e,o:o+b].astype(np.float32)@iv).astype(np.int32)%p).astype(np.float32)
   for t in range(o+b,n,3072):
    v=min(t+3072,n);rr=t-(o+b)
    C=(L@top[:,rr:rr+(v-t)]).astype(np.int32)
    C-=A[s:e,t:v];np.negative(C,out=C);np.remainder(C,p,out=C);A[s:e,t:v]=C
  if (o//blk)%20==0:print('pivots',o+b,'of',n,flush=True)
 return True,n
if __name__=='__main__':
 k,D,p,ns,per=map(int,sys.argv[1:]);now=time.monotonic();A=make(k,D,p,ns,per)
 print('memory after generation',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 ok,r=low_peak_full(A,p)
 print(k,D,p,'full minor',ok,r,'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'time',round(time.monotonic()-now,2),flush=True)

~~~~~~


<a id="item-9bc83c58ce08"></a>

### astra_max_plane/five_cost_semigroup.py

~~~~~~py
"""31-dimensional exposed-face lattice for five-dimensional true-cut cost; exact weighted quotient Dijkstra and positive normal form. Native rational/integer vectors; no optimization solver relied on for the theorem."""
from pathlib import Path
from fractions import Fraction
from itertools import permutations
from heapq import heappop,heappush
from math import lcm
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import numpy as np,json,sys
from five7_cut_frontier import gen
P=Path(__file__).parent
def solve(callback=None):
 A,C,H=gen();w=np.array([[3,2,3][min(i.bit_count(),6-i.bit_count())-1]for i in range(1,32)]);D=10*(3+C)-A@w;X=Matrix(A[D==0].T.tolist());M=hermite_normal_form(X);assert M.shape==(31,31)and abs(M.det())==320;Bi=M.inv();Q=lcm(*(int(a.q)for a in Bi));B=np.array((Q*Bi).tolist(),dtype=np.int64);B=B[np.any(B%Q,axis=1)]%Q
 def tail(v):return tuple((B@v%Q).tolist())
 X0=np.array([[i>>j&1 for i in range(1,32)]for j in range(5)],dtype=int);ch=np.array([(-1)**i.bit_count()for i in range(1,32)])
 def cls(v):return (int(ch@v%10),*((X0@v%2).tolist()))
 assert len({cls(row)for row in A[D==0]})==1 and cls(A[D==0][0])==(0,)*6
 add=lambda a,b:tuple((u+v)%(10 if i==0 else 2)for i,(u,v)in enumerate(zip(a,b))); O=cls(np.zeros(31,dtype=int));S={}
 for j,row in enumerate(np.eye(31,dtype=int)):a=cls(row);S[a]=min(S.get(a,(100,)),(int(w[j]),j+1))
 for j,row in enumerate(A):
  if D[j]:a=cls(-row);S[a]=min(S.get(a,(100,)),(int(D[j]),-(j+1)))
 assert all(c>0 for c,i in S.values());V={O:0};path={O:[]};h=[(0,O)]
 while h:
  d,v=heappop(h)
  if d!=V[v]:continue
  for g,(b,j)in S.items():
   k=add(v,g);c=d+b
   if c<V.get(k,10**6):V[k]=c;path[k]=path[v]+[j];heappush(h,(c,k))
 assert len(V)==320;G=[];print('active classes',X.shape,'index',len(V),'exponent',Q,'weight types',len(S),'diameter',max(V.values()));
 for k in range(10):
  g=cls(-k*np.ones(31,dtype=int));z=V[g];assert(78*k+z)%10==0;G.append(z);
  if callback is not None:callback(k,z,path[g],A,C,H,D,w)
  print(k,z,(78*k+z)//10,path[g])
 return G
if __name__=='__main__':solve()

~~~~~~


<a id="item-f2966786b6b4"></a>

### astra_max_plane/five_small_cost_witness.py

~~~~~~py
import sys,json
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from five_cost_semigroup import solve
P=Path(__file__).parent
def native(js,k):
 X=np.array([[i>>j&1 for j in range(6)]for i in range(1,32)],dtype=int);a=np.zeros(31,dtype=int);h=c=0
 for v,d,m in js:
  assert v>0 and len(m)==6 and sum(m)==2*d and d>0;a+=v*(X@m==d);h+=3*v;c+=v*(m.count(0)==4 and m.count(d)==2)
 assert a.min()>=k;return h+c
def work(r,gap,path,A,C,H,D,w):
 if r==0:return
 I=np.flatnonzero(D==0);T=np.zeros(31,dtype=int);ex=[]
 for j in path:
  if j>0:T[j-1]+=1
  else:T-=A[-j-1];ex.append(-j-1)
 for q in range(int(sys.argv[1]),int(sys.argv[2])+1):
  k=10*q+r;fn=P/'certificate_examples'/f'five_paid_canonical_{k}.json'
  if fn.exists():break
  d=k+T
  if min(d)<0:continue
  z=milp(np.ones(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,k+5),constraints=LinearConstraint(A[I].T,d,d),options={'threads':1,'time_limit':float(sys.argv[3])});
  if z.x is None:continue
  u=np.rint(z.x).astype(int);assert np.all(u>=0)and all(u@A[I]==d);W=[(int(v),int(H[i][0]),list(map(int,H[i][1:])))for v,i in zip(u,I) if v]+[(1,int(H[i][0]),list(map(int,H[i][1:])))for i in ex];val=native(W,k);assert 10*val-78*k==gap;fn.write_text(json.dumps(W,separators=(',',':'))+'\n');print('native yes',k,val,flush=True);break
if __name__=='__main__':
 if len(sys.argv)==1:
  out=[];B=[0,9,16,24,32,40,48,56,63,71]
  for fn in sorted((P/'certificate_examples').glob('five_paid_canonical_*.json')):
   k=int(fn.stem.split('_')[-1]);u=native(json.loads(fn.read_text()),k);assert u==78*(k//10)+B[k%10];out.append((k,u))
  print(sorted(out))
 else:solve(work)

~~~~~~


<a id="item-fcbaf7459330"></a>

### astra_max_plane/five_two_flags.py

~~~~~~py
"""Exact rational affine coefficient flags of the two red orbits for the S5 invariant quintic.
Exploratory calculation: test the full x-independent conormal graded subsystem, not all 79 candidates."""
import sympy as sp, numpy as np,sys
from itertools import combinations,product
from math import comb
z=sp.symbols('z');q=sp.symbols('h q2 q3 q4 q5');h,*qq=q
r=sp.Rational(1,3);Q=h*(z**5-z**4)+qq[0]*z**3-qq[1]*z**2+qq[2]*z-qq[3]
def M(L):return sp.Matrix([[l.expand().coeff(x) for x in q] for l in L])
A=M([h]+[sp.diff(Q,z,j).subs(z,r)/sp.factorial(j) for j in (3,2,1,0)]);wa=[0,1,2,3,4]
B=M([h,sp.diff(Q,z,2).subs(z,1)/2,sp.diff(Q,z).subs(z,1),Q.subs(z,-1),Q.subs(z,1)]);wb=[0,1,2,2,3]
W=sp.Matrix([1,sp.Rational(10,25),sp.Rational(10,125),sp.Rational(5,625),sp.Rational(1,3125)])
E=sp.eye(5);Aw=A.inv()[:,0];Bw=B.inv()[:,0];wt=(0,2,3,4,5)
def space(a,b,d):
 L=[A.inv()[:,i] for i in range(5) if wa[i]<a]+[B.inv()[:,i] for i in range(5) if wb[i]<b]+[E[:,i] for i in range(5) if wt[i]>d]
 return (sp.Matrix.hstack(*L).T if L else sp.zeros(0,5)).nullspace()
def bi_basis():
 Ys=[]
 for t in range(8,1,-1):
  for a in range(1,5):
   b=t-a
   if not 1<=b<=3:continue
   for u in space(a,b,5):
    if sp.Matrix.hstack(*[v for v,_,_ in Ys],u).rank()>len(Ys):Ys.append((u,a,b))
 assert len(Ys)==3
 X=[]
 for d in range(3,6):
  for v in space(1,1,d):
   if sp.Matrix.hstack(*X,v).rank()>len(X):X.append(v)
 assert len(X)==3
 Y=sp.Matrix.hstack(*[v for v,_,_ in Ys]);X=sp.Matrix.hstack(*X);C=sp.linsolve((X,Y[:,0]))
 Change=sp.Matrix.hstack(*[sp.Matrix(list(sp.linsolve((X,Y[:,j])))[0]) for j in range(3)])
 return Ys,X,Change
def solve(h,k,D,p,Ys,X,Change):
 sh=[(a,b,h-a-b) for a in range(h+1) for b in range(h-a+1)];ix={u:i for i,u in enumerate(sh)}
 cols=[u for u in sh if all(sum(i*j[t] for i,j in zip(u,Ys))>=k for t in (1,2))]
 bad=[u for u in sh if sum(i*j for i,j in zip(u,(3,4,5)))>D]
 if not cols:return 0,False
 A=np.zeros((len(bad),len(cols)),dtype=np.int32);bi={u:i for i,u in enumerate(bad)}
 def mod(c):return int(c.p)*pow(int(c.q),-1,p)%p
 T=np.array([[mod(Change[i,j]) for j in range(3)] for i in range(3)],dtype=int)
 base=[[1]+[0]*h for i in range(3)]
 # coeff evaluation in the ambient X variables at X2=1; fixed homogeneity h.
 for j,u in enumerate(cols):
  cur=np.zeros((h+1,h+1),dtype=np.int64);cur[0,0]=1
  for s,n in enumerate(u):
   for _ in range(n):
    nxt=T[2,s]*cur;nxt[1:]+=T[0,s]*cur[:-1];nxt[:,1:]+=T[1,s]*cur[:,:-1];cur=nxt%p
  A[:,j]=[cur[v[0],v[1]] for v in bad]
 # RF elimination with source white row via basis.
 white=np.array([np.prod([pow(mod(v.dot(W)),j,p) for (v,_,_),j in zip(Ys,u)])%p for u in cols],dtype=np.int32)
 def rk(A):
  A=A.copy();m=0
  for j in range(A.shape[1]):
   I=np.flatnonzero(A[m:,j])
   if not len(I):continue
   s=m+int(I[0]);A[[s,m]]=A[[m,s]];v=A[m]*pow(int(A[m,j]),-1,p)%p
   A[m+1:]=(A[m+1:]-A[m+1:,j,None]*v)%p;m+=1
   if m==len(A):break
  return m
 dim=len(cols)-rk(A);act=rk(np.vstack((A,white)))>len(cols)-dim
 print('h',h,'cols',len(cols),'bad',len(bad),'ker',dim,'white?',act,flush=True)
 return dim,act
if __name__=='__main__':
 k,D,p=map(int,sys.argv[1:]);Y,X,C=bi_basis();print('red orders and white',[(a,b,v.dot(W)) for v,a,b in Y],'change=',C,flush=True)
 for h in range((k+1)//2,D//3+1):solve(h,k,D,p,Y,X,C)

~~~~~~


<a id="item-fa3adff43d32"></a>

### astra_max_plane/five_uniform_true_cut_cost.py

~~~~~~py
"""Exact five-dimensional fractional and integer equality witnesses for cost=3m+c. Search is optional and an unsuccessful search is not an obstruction."""
import numpy as np
from pathlib import Path
from itertools import permutations
import json,sys
from math import comb
P=Path(__file__).parent;N=6;X=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);Z=[(1,(-1,0,0,1,1,1)),(2,(0,0,1,1,1,1)),(3,(1,1,1,1,1,1))];cost=lambda a,d:4 if set(a)=={0,d}and sum(v==d for v in a)==2 else 3
def verify(H,k):
 r=np.array([sum(v*(sum(a) == 2*d and int(x@a)==d) for v,d,a in H) for x in X]);c=sum(v*cost(a,d)for v,d,a in H);assert set(r)=={k}and 5*c==39*k;return c
def try10(k,secs):
 from five7_cut_frontier import gen
 from scipy.optimize import milp,Bounds,LinearConstraint
 A,C,H=gen();lev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);y=np.array([[3,2,3][i-1]for i in lev]);cost=C+3;live=np.flatnonzero(A@y==10*cost);B=A[live].T;assert min(B.sum(axis=0))==10
 # orbits under cyclic subgroups and no restriction; any feasible witness verified on the actual 31 points; unfound does not imply NO.
 ix={tuple(H[i]):j for j,i in enumerate(live)};perms=[[0,1,2,3,4,5],[1,2,0,4,5,3],[1,2,3,4,0,5],[1,2,3,4,5,0],[1,0,3,2,5,4],[1,2,0,3,4,5]]
 for p in perms[1:]+perms[:1]:
  rem=set(range(len(live)));O=[]
  while rem:
   j=min(rem);Q=[];d,*a=H[live[j]]
   while j not in Q:
    Q.append(j);a=[a[z]for z in p];j=ix[(d,*a)]
   rem-=set(Q);O.append(Q)
  M=np.stack([B[:,o].sum(axis=1)for o in O],axis=1)
  z=milp(np.ones(len(O)),integrality=np.ones(len(O)),bounds=Bounds(0,k),constraints=LinearConstraint(M,k,k),options={'threads':1,'time_limit':secs})
  if z.x is None:continue
  w=np.rint(z.x).astype(int);assert np.all(M@w==k);ans=[(int(v),int(H[live[j]][0]),list(map(int,H[live[j]][1:])))for v,o in zip(w,O) if v for j in o];c=verify(ans,k);print('YES',k,c,len(ans),p,flush=True);(P/'certificate_examples'/f'five_cost_uniform_{k}.json').write_text(json.dumps(ans,separators=(',',':'))+'\n');return True
 return False
if __name__=='__main__':
 H=[(1,d,a)for d,u in Z[:2]for a in set(permutations(u))]+[(3,*Z[2])];print('explicit 30-cover',verify(H,30),sum(v for v,d,a in H),flush=True)
 S=[(3,1,(-1,-1,1,1,1,1)),(10,1,(-1,0,0,1,1,1)),(26,1,(0,0,0,0,1,1)),(2,2,(0,0,1,1,1,1)),(1,3,(1,1,1,1,1,1))];big=[(q,d,a)for q,d,z0 in S for a in set(permutations(z0))];assert len(big)==106;print('full-active 460-cover',verify(big,460),'sheets',sum(q for q,d,a in big))
 for fname in sorted((P/'certificate_examples').glob('five_cost_uniform_*.json')):
  k=int(fname.stem.split('_')[-1]);print('verified',k,verify(json.loads(fname.read_text()),k),flush=True)
 if len(sys.argv)>1:try10(int(sys.argv[1]),float(sys.argv[2]))

~~~~~~


<a id="item-deaf133d0fd5"></a>

### astra_max_plane/five_white_invariants.py

~~~~~~py
"""Projective S5-symmetric WHITE jets in five squared-centered coordinates.
Every row is a true rational ordinary degree condition, evaluated modulo p.
A full minor rules out a protected polynomial; a deficient minor proves nothing positive.
"""
from itertools import combinations
from math import comb
import sys,time,random,resource
import numpy as np
from four_catalan_third import compact_full
def build(k,D,p,ns,nrows_filter=0):
 L=k-1;rng=random.Random(728453712);rng2=random.Random(381249)
 assert p>k and p<256 and all(p%d for d in range(2,int(p**.5)+1)) and p not in [2,5]
 sh=[]
 for a in range(L//2+1):
  for b in range((L-2*a)//3+1):
   for c in range((L-2*a-3*b)//4+1):
    for d in range((L-2*a-3*b-4*c)//5+1):sh.append((a,b,c,d))
 sh.sort(key=lambda v:(sum((i+2)*x for i,x in enumerate(v)),v))
 sh=np.array(sh,dtype=np.int32);wt=sh@np.array([2,3,4,5],dtype=np.int32);w=np.arange(k,dtype=np.int32)
 rows=[(s,ll)for s in range(16)for ll in range(L,(D-s.bit_count())//2,-1) if ll>=0]; nr=len(rows)
 nrows_filter=nrows_filter or nr; assert 1<=nrows_filter<=nr
 mat=np.empty((ns*nrows_filter,len(sh)),dtype=np.uint8);jrow=0
 inv=[0]+[pow(i,-1,p)for i in range(1,k+1)]
 coeff=np.empty((k,k),dtype=np.int32);coeff[:,0]=1
 for h in range(1,k):coeff[:,h]=coeff[:,h-1]*(D*inv[2]-w-h+1)%p*inv[h]%p
 diag={}
 for s,l in rows:
  if l not in diag:
   m=l-w[:,None]-w[None,:];diag[l]=np.where(m<0,k,m)
 bc=np.array([comb(2*i,i)%p for i in range(k)],dtype=np.int32)
 maxby=np.bincount(wt).max()
 print('projective symmetric squared white jets: k,D,p,n_dirs,rows/per,size,max-shell',k,D,p,ns,nrows_filter,mat.shape,maxby,flush=True)
 for j in range(ns):
  v=[rng.randrange(p)for i in range(4)];mean=sum(v)*inv[5]%p; cent=[(a-mean)%p for a in v+[0]]
  E=[1]+[0]*5
  for a in cent:
   for i in reversed(range(1,6)):E[i]=(E[i]+a*E[i-1])%p
  assert E[1]==0
  value=np.ones(len(sh),dtype=np.int32)
  for i,e in enumerate(E[2:]):
   pw=np.array([pow(e,t,p)for t in range(1+L//(2+i))],dtype=np.int32)
   value=value*pw[sh[:,i]]%p
  delta=np.array([pow(-4*mean,i,p)for i in range(k)],dtype=np.int32)
  Z=coeff*delta[None,:]%p
  hs=[np.array([int(i==0) for i in range(k)],dtype=np.int32)]
  one=[bc*np.array([pow(a,i,p)for i in range(k)],dtype=np.int32)%p for a in v]
  for s in range(1,16):
   bit=s&-s;hs.append(np.convolve(hs[s^bit],one[bit.bit_length()-1])[:k]%p)
  targets=(rows if nrows_filter==nr else rng2.sample(rows,nrows_filter))
  for s,l in targets:
   H=np.append(hs[s],np.int32(0));jv=(Z*H[diag[l]]).sum(axis=1)%p
   mat[jrow]=value*jv[wt]%p;jrow+=1
 assert len(mat)==jrow
 return mat
def run(k,D,p,ns,nrows_filter=0):
 st=time.monotonic();A=build(k,D,p,ns,nrows_filter)
 print('generated seconds',round(time.monotonic()-st,2),flush=True)
 ok,r=compact_full(A,p)
 print('k,D,p',k,D,p,'full nonzero minor',ok,'number of pivots',r,'time',round(time.monotonic()-st,2),'maxresident MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return ok,r
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-0d46100dfe66"></a>

### astra_max_plane/full_sym_first.py

~~~~~~py
"""Exploratory first-period search with single-negative augmented orbits; only successful native integer multiplicities are evidence."""
from math import comb,lcm
from fractions import Fraction as F
from pathlib import Path
import json,sys
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
def go(N,T=2):
 n=N-1;K=lcm(*(t*(N-t)for t in range(1,N)));s=n//2+1 if N%2==0 else N//2
 e=np.array([[1]+[comb(t-1,a-1)+comb(N-t-1,a-1)for a in range(3,N)]for t in range(1,N//2+1)],dtype='int64');y=np.array([K//(t*(N-t))for t in range(1,N//2+1)],dtype='int64');ub=[min(y[i]//int(e[i,j])for i in range(len(y))if e[i,j])for j in range(e.shape[1])]
 if N<=32:
  r=milp(np.zeros(e.shape[1]),integrality=np.ones(e.shape[1]),bounds=Bounds(0,ub),constraints=LinearConstraint(e,y,y),options={'time_limit':T,'mip_rel_gap':0,'presolve':True})
  if r.x is not None:
   w=list(map(int,np.rint(r.x)));assert all(sum(int(z)*c for z,c in zip(row,w))==int(Y)for row,Y in zip(e,y));print(N,K,'yes',w,flush=True);return w
  print(N,K,'?',r.status,flush=True)
if __name__=='__main__':
 out={}
 for n in map(int,sys.argv[1:]):
  x=go(n);out[n]=x
 (Path(__file__).parent/'certificate_examples'/'full_sym_first_small.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

~~~~~~


<a id="item-8f3a59e3ce44"></a>

### astra_max_plane/full_sym_first_all.py

~~~~~~py
from math import lcm,comb,factorial,prod
from functools import cache
from collections import Counter
from full_sym_period import parts
import sys
def go(N,K=None):
 if K is None:K=lcm(*(t*(N-t)for t in range(1,N)))
 y=tuple(K//(t*(N-t))for t in range(1,N//2+1));vs=[]
 for b in parts(N-2):
  bb=list(b)+[0]*(N-len(b));cc=[1-i for i in bb];h=Counter(cc);M=factorial(N)//prod(factorial(v)for v in h.values());D={(0,0):1}
  for a in cc:
   D2=dict(D)
   for (i,x),z in D.items():
    if i+1<=N//2:D2[i+1,x+a]=D2.get((i+1,x+a),0)+z
   D=D2
  v=tuple(M*D.get((s,1),0)//(s*(N-s)*comb(N,s))for s in range(1,N//2+1));assert all(M*D.get((s,1),0)%(s*(N-s)*comb(N,s))==0 for s in range(1,N//2+1))
  if all(z<=Y for z,Y in zip(v,y)):vs.append((v,b))
 print('eligible',N,K,len(vs),'of',len(list(parts(N-2))),flush=True)
 from scipy.optimize import milp,LinearConstraint,Bounds
 import numpy as np
 A=np.array([v for v,b in vs],dtype='int64').T
 r=milp(np.zeros(len(vs)),integrality=np.ones(len(vs)),bounds=Bounds(0,np.array([min(yk//int(h)for h,yk in zip(v,y)if h)for v,b in vs])),constraints=LinearConstraint(A,y,y),options={'time_limit':10,'mip_rel_gap':0})
 print('result',r.status,r.x is not None)
 if r.x is not None:
  X=np.rint(r.x).astype('int64');assert np.all(A@X==y);print([(b,int(j)) for (_,b),j in zip(vs,X)if j])
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-11f0e2c6c9d1"></a>

### astra_max_plane/full_sym_period.py

~~~~~~py
from fractions import Fraction as F
from collections import Counter
from math import lcm,gcd,factorial,comb,prod
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def parts(n,m=999):
 if n==0:yield ();return
 for j in range(1,min(n,m)+1):
  for z in parts(n-j,j):yield (j,)+z
def invariants(n):
 N=n+1;v=[]
 for b in parts(n-1):
  c=[1-z for z in b]+[1]*(N-len(b));h=Counter(c);M=factorial(N)//prod(factorial(s)for s in h.values());dp={(0,0):1}
  for a,t in h.items():
   tmp={}
   for (s,w),z in dp.items():
    for j in range(min(t,N//2-s)+1):key=(s+j,w+j*a);tmp[key]=tmp.get(key,0)+z*comb(t,j)
   dp=tmp
  z=[M*dp.get((s,1),0)//comb(N,s)for s in range(1,N//2+1)];assert all((M*dp.get((s,1),0))%comb(N,s)==0 for s in range(1,N//2+1));v.append(z)
 L=lcm(*range(1,n+1));H=sum(F(1,s)for s in range(1,n+1));mult=N//gcd(N,2);basic=mult//gcd(int(L*H),mult)
 A=Matrix(v).T;B=hermite_normal_form(A);x=B.inv()*Matrix([1]*B.rows);k=lcm(*(int(z.q)for z in x));return n,N,L,k//L,basic,len(v)
if __name__=='__main__':
 import sys
 for n in range(2,int(sys.argv[1])+1):print(invariants(n),flush=True)

~~~~~~


<a id="item-61af4b09aae3"></a>

### astra_max_plane/one_tight_construct.py

~~~~~~py
"""Exact one-prescribed-binary-axis certificates for the sharp tiny-slack residue classes.
Prime-block elimination only finds the coefficients. The output verifier uses raw dot products, all vertices.
"""
import sys,itertools,json,random
from pathlib import Path
from fractions import Fraction as F
from math import gcd,lcm,comb,prod
import numpy as np
from star_cover_witness import zeta,solve_mod,profile,superset_inv

def arithmetic(n):
 H=sum((F(1,j)for j in range(1,n+1)),F(0));d=H.denominator;A=H.numerator;a=d&-d
 g,s=max((gcd(d,s*comb(n,s)),s) for s in range(1,n+1) if (gcd(d,s*comb(n,s))&-gcd(d,s*comb(n,s)))==a);k=(-d//g*pow(A,-1,d))%d;assert k%2 and F(k)*H+F(1,g)==-((-k*H).numerator//H.denominator);return H,d,g,s,k

def verify(w):
 n,k,E=w['n'],w['k'],w['excess_mask'];G=w['G'];H=sum(F(1,j)for j in range(1,n+1));q=E.bit_count()*comb(n,E.bit_count());pts=list(range(1,1<<n));rows=[0]*(1<<n);d=[0]*n;size=0
 for f in w['planes']:
  v=f['normal'];c=f['mult'];assert isinstance(c,int) and c>0 and v[0]in (0,1) and sum(z not in(0,1)for z in v)<=1;size+=c
  for i in range(n):d[i]+=c*(v[i]!=0)
  for s in pts:rows[s]+=c*(sum(v[i]for i in range(n)if s>>i&1)==1)
 assert all(rows[s]==k+(q//G if s==E else 0)for s in pts)and size==k*H+F(1,G)and d[0]==k and min(d[1:])>k
 assert G>n*(n-1) and q%G==0 and min(rows[1:])==k and w['size']==size;return d

def build(n,tries):
 H,d,G,s,r=arithmetic(n);N=1<<n;L=lcm(*range(1,n+1));t=np.array([a.bit_count()for a in range(N)],dtype=np.int64);Q=s*comb(n,s);cols=[w for w in profile(n)if w[1]!=0];orders=np.array([lcm(*range(1,v[2]+1))for v in cols],dtype=np.int64);M=np.arange(N,dtype=np.int64);A=np.stack([zeta((t[M&a]-h*((M>>i)&1)==1).astype(np.int64),-1)for a,i,h in cols],axis=1);basis=np.array([0]+[L//(j.bit_count()*comb(n,j.bit_count()))for j in range(1,N)],dtype=np.int64)
 primes=[]
 for p in range(2,n+1):
  if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  ids=np.flatnonzero((t!=0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);primes.append((p,m,ids,fac,(A[ids]*fac[:,None])%m))
 best=None
 for attempt in range(tries):
  rng=random.Random(731201+attempt);E=sum(1<<i for i in ([*range(s)] if attempt%2==0 else [*range(1,s+1)]));k=r+d*(attempt//2%(L//d));y=np.array([0]+[k+int(v==E)*(Q//G)for v in range(1,N)],dtype=np.int64);Y=zeta(y,-1);x=np.zeros(len(cols),dtype=np.int64);l=1
  jj=list(range(len(cols)));rng.shuffle(jj)
  if attempt%3!=2:jj.sort(key=lambda i:cols[i][2]);jj=np.array(jj,dtype=np.int64)
  for p,m,ids,fac,AA in primes:
   B=Y[ids]*fac%m;z=np.empty(len(cols),dtype=np.int64);z[jj]=solve_mod(AA[:,jj],B,p,m);assert not np.any((AA@z-B)%m);x+=l*((z-x)*pow(l,-1,m)%m);l*=m
  assert l==L;x%=orders;R=Y-A@x
  assert np.all(R[1:]%t[1:]==0);R[1:]=(R[1:]//t[1:])*np.where(t[1:]%2,1,-1);binx=np.array(superset_inv(R),dtype=np.int64);j=max(0,max(-(int(v)//int(b)) for v,b in zip(binx[1:],basis[1:])));K=k+j*L
  if best is not None and K>=best:continue
  binx+=j*basis;assert min(binx[1:])>=0;planes=[{'normal':[int(a>>i&1)for i in range(n)],'mult':int(binx[a])}for a in range(1,N)if binx[a]]+ [{'normal':[int((a>>t)&1)-h*int(t==i)for t in range(n)],'mult':int(c)}for(a,i,h),c in zip(cols,x)if c];w=dict(n=n,k=K,size=int(K*H+F(1,G)),G=G,excess_mask=E,protected_index=0,planes=planes);d_i=verify(w);best=K;out=Path(__file__).parent/'certificate_examples'/('one_tight_raw_n%d.json'%n);out.write_text(json.dumps(w,separators=(',',':'))+'\n');print('n',n,'attempt',attempt,'k',K,'m',w['size'],'G',G,'axes',d_i,'nneg',int(np.sum(x)),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--verify':
  for f in sys.argv[2:]:w=json.loads(Path(f).read_text());print(w['n'],w['k'],w['size'],'valid all',2**w['n']-1,'vertices, axis costs',verify(w))
 else:build(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 12)

~~~~~~


<a id="item-ef70ec1f5d61"></a>

### astra_max_plane/one_tight_native.py

~~~~~~py
"""Construct small one-star, one-designated-tight witnesses. Successful outputs always checked at all native points."""
import sys,json,random,itertools
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from math import comb
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint

def run(n,k,s,inc,blocks,time=8):
 # designated good axis always index 0. Residue support target any s-set with prescribed inc.
 E={j for j in range(1,1+s-inc)}|({0}if inc else set());pts0=np.array(list(itertools.product(range(2),repeat=n))[1:],dtype=np.int32); em=tuple(int(i in E)for i in range(n));rhs=np.array([k+int(tuple(v)==em)for v in pts0],dtype=np.int32);Q=s*comb(n,s);H=sum(F(1,i) for i in range(1,n+1));size=k*H+F(1,Q);assert size.denominator==1
 cuts=[];i=0
 for b in blocks:cuts.append(range(i,i+b));i+=b
 assert i==n and cuts[0]==range(1);G=defaultdict(set)
 for A in range(1,1<<n):
  v=tuple((A>>j)&1 for j in range(n));R=[v]
  for i in range(1,n):
   if not v[i]:continue
   for t in range(2,sum(v)):
    a=list(v);a[i]=1-t;R.append(tuple(a))
  for z in R:G[sum((tuple(sorted(z[j]for j in c))for c in cuts),())].add(z)
 gs=[sorted(z) for z in G.values()];C=np.array([np.sum(pts0@np.array(v,dtype=np.int32).T==1,axis=1)for v in gs],dtype=np.int32).T
 rows=np.unique(C,axis=0,return_index=True)[1];A=C[rows];b=rhs[rows];names=[str(z)for z in blocks];r=milp(np.zeros(len(gs)),integrality=np.ones(len(gs)),constraints=LinearConstraint(A,b,b),bounds=Bounds(0,int(size)),options={'time_limit':time,'mip_rel_gap':0,'presolve':True,'threads':1});print(n,k,em,blocks,len(gs),len(A),r.status,r.x is not None,flush=True)
 if r.x is None:return False
 x=np.rint(r.x).astype('int64');assert min(x)>=0 and np.array_equal(C@x,rhs);planes=[{'normal':list(v),'mult':int(w)}for orb,w in zip(gs,x)if w for v in orb];assert sum(a['mult']for a in planes)==size.numerator and all(a['normal'][0]in (0,1)for a in planes);D=[sum(a['mult']for a in planes if a['normal'][j])for j in range(n)];assert D[0]==k and all(z>k for z in D[1:]);path=Path(__file__).parent/'certificate_examples'/('one_tight_n%d_k%d.json'%(n,k));path.write_text(json.dumps(dict(n=n,k=k,size=int(size),excess_point=em,group=blocks,axis_counts=D,planes=planes),separators=(',',':'))+'\n');print('CERT',path.name,'number of distinct traces',len(planes),'axes',D,flush=True);return True
if __name__=='__main__':
 n,k,s=map(int,sys.argv[1:4]);time=int(sys.argv[4]) if len(sys.argv)>4 else 10
 for inc in (1,0):
  a=s-inc;b=n-1-a
  for P in [[a,b],([a,1,b-1]if b>1 else []),([1,a-1,b]if a>1 else []),([a-1,1,b-1,1]if a>1 and b>1 else [])]:
   if P and run(n,k,s,inc,[1,*P],time):sys.exit(0)

~~~~~~


<a id="item-383bd9ef4937"></a>

### astra_max_plane/period_ternary.py

~~~~~~py
"""Local ternary repairs of the fractional binary 8D fundamental-period cover.
No lower bound is inferred by filtering orbit columns. All successes written only after a native integer check."""
from star_period_search import variants,comp
from star_cover_witness import zeta
from math import comb
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import numpy as np,json,sys
def make(mode,star=False):
 n=8;N=256;L=840;t=np.array([s.bit_count()for s in range(N)],dtype=np.int64);pts=np.array([[s>>j&1 for j in range(8)]for s in range(N)],dtype=np.int16)
 key=variants(n,mode);G=defaultdict(list)
 for b in comp(9,7):
  c=tuple(1-x for x in b)
  if star and sum(x<0 for x in c[:-1])>1:continue
  G[key(c)].append(c)
 groups=list(G.values());C=np.array([np.count_nonzero(pts@np.array(v,dtype=np.int16)[:,:n].T==1,axis=1)for v in groups]).T
 D=zeta(C,-1);sg=np.array([0]+[((-1)**(s-1))*L//s for s in t[1:]],dtype=np.int64);D=D*sg[:,None]
 for j in range(n):
  i=1<<j;V=D.reshape(-1,2*i,D.shape[1]);V[:,:i]-=V[:,i:]
 # Every ordinary binary column orbit forms in coefficient space exactly an orbit indicator; fixes hidden reference.
 drows=np.array([3*280*L//(int(s)*comb(n,int(s)))for s in t[1:]],dtype=np.int64);A=D[1:].T
 assert np.all(drows%L==0);need=drows//L
 # distinct native matrix constraints.
 _,rr=np.unique(A.T,axis=0,return_index=True);rr=sorted(rr);A=A[:,rr];need=need[rr]
 ids=np.array([j for j,v in enumerate(groups)if not all(all(x in (0,1)for x in c[:8])for c in v) and len(v)<=761],dtype=np.int32)
 mat=A[ids]
 goods=[(tuple(map(int,3*v//L)),[int(j)])for j,v in zip(ids,mat)if np.all(3*v%L==0)]
 # Pairs whose non3 residues cancel, retain those realistic at low cost.
 classes=defaultdict(list)
 for j,x in enumerate(mat):classes[(3*x%L).tobytes()].append(j)
 for z,sub in classes.items():
  if not np.any(np.frombuffer(z,dtype=np.int64)):continue
  other=classes.get(((-np.frombuffer(z,dtype=np.int64))%L).tobytes(),[])
  for i in sub:
   for j in other:
    if j<i or len(groups[ids[i]])+len(groups[ids[j]])>300:continue
    v=3*(mat[i]+mat[j])//L;goods.append((tuple(map(int,v)),[int(ids[i]),int(ids[j])]))
 # Remove only exact duplicate coefficient vectors (not costs).
 seen={}
 for v,src in goods:
  if not any(x%3 for x in v):continue
  if v not in seen:seen[v]=src
 goods=list(seen.items());print(mode,'rows',len(rr),'groups',len(groups),'distinct ternary repairs',len(goods),flush=True)
 return groups,C,D[1:],rr,need,goods
def seek(mode):
 from scipy.optimize import milp,Bounds,LinearConstraint
 G,C,D,rr,need,goods=make(mode)
 if not goods:return
 g=np.array([x for x,_ in goods],dtype=np.int32);cost=np.array([sum(len(G[j])for j in js)for _,js in goods]);lens=len(need)
 def check(u,label):
  v=dict();u=np.asarray(u)
  for i in np.flatnonzero(u):
   for o in goods[i][1]:v[o]=v.get(o,0)+int(u[i])
  real=3*280*840//(np.array([s.bit_count()*comb(8,s.bit_count())for s in range(1,256)],dtype=np.int64))
  rem=real.copy()
  for j,a in v.items():rem-=3*a*D[:,j]
  if np.any(rem%2520)or np.any(rem<0):return False
  b=rem//2520;planes=Counter()
  for j,a in v.items():
   for c in G[j]:planes[c[:8]]+=a
  for s,mu in enumerate(b,1):
   if mu:planes[tuple(s>>j&1 for j in range(8))]+=int(mu)
  vs=[sum(mu for c,mu in planes.items() if sum(x for j,x in enumerate(c)if s>>j&1)==1)for s in range(256)]
  assert vs==[0]+[280]*255 and sum(planes.values())==761
  out=dict(n=8,k=280,size=761,uniform=True,group=mode,method=label,planes=[dict(normal=list(x),multiplicity=int(mu))for x,mu in planes.items()])
  (Path(__file__).parent/'certificate_examples/first_period_n8_k280.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('EXACT 8D PERIOD',mode,label,len(planes),flush=True);return True
 # Enumerate all selections of up to four repair bundles via two-sums on the ternary syndrome.
 nz=len(goods);order=np.argsort(cost);small=order[cost[order]<=240][:650]
 key=lambda v:np.asarray(v%3,dtype=np.int8).tobytes()
 E=defaultdict(list);E[key(np.zeros(lens,dtype=int))].append(())
 for i in small:E[key(g[i])].append((i,))
 for a,i in enumerate(small):
  for j in small[a:]:
   if cost[i]+cost[j]<=500:E[key(g[i]+g[j])].append((i,j))
 tests=0
 for k,ps in E.items():
  other=E.get(key(need-np.frombuffer(k,dtype=np.int8)),[])
  for a in ps:
   for b in other:
    ix=a+b
    if sum(cost[i]for i in ix)>761:continue
    tests+=1;v=need-g[list(ix)].sum(axis=0) if ix else need
    if min(v)>=0:
     u=np.zeros(nz,dtype=int)
     for i in ix:u[i]+=1
     if check(u,'four ternary bundles'):return True
    if tests>=1500000:break
   if tests>=1500000:break
  if tests>=1500000:break
 print('syndrome pair tests',tests,flush=True)
 # Threshold-only linear constraints in binary-coefficient space; every small returned row is independently expanded.
 A=np.column_stack([g.T,3*np.eye(lens,dtype=np.int32)])
 obj=np.r_[cost,np.zeros(lens)];ub=np.r_[761//cost,np.full(lens,761)]
 res=milp(obj,integrality=np.ones(nz+lens),constraints=LinearConstraint(A.astype(float),need,need),bounds=Bounds(0,ub),options={'time_limit':15,'threads':1})
 print('restricted ternary MILP',res.status,res.x is not None,flush=True)
 if res.x is not None:return check(np.rint(res.x[:nz]).astype(int),'ternary constructive integer program')
 return False
if __name__=='__main__':
 for s in sys.argv[1:]or ['pairs4D','pairs4C','D4D4','dihe8','cycle8','pairs4P']:
  if seek(s):break

~~~~~~


<a id="item-9ea7181e3d43"></a>

### astra_max_plane/seven_14_cramer.cpp

~~~~~~cpp
// Independent 7D near-facet audit directly over sorted EIGHT augmented coefficients,
// with only Hadamard (14 and 32), no rank databases, seven_orbits file, search solver, or floating point.
#include <array>
#include <numeric>
#include <map>
#include <set>
#include <vector>
#include <cassert>
#include <algorithm>
#include <cstdlib>
#include <iostream>
using namespace std;using T=array<int,4>;using K=array<int,9>;int a[8],sums[128],lay[128],cw[128];long long tested=0;map<T,set<K>> types;
bool rank7(int *hit,int z){int E[7][7]{};int mask=0;for(int h=0;h<z;h++){int c[7]{};for(int j=0;j<7;j++)c[j]=(hit[h]>>j)&1;for(int j=0;j<7;j++){if(!c[j])continue;if(!(mask>>j&1)){copy(c,c+7,E[j]);mask|=1<<j;break;}int f=c[j],g=E[j][j];for(int l=j+1;l<7;l++)c[l]=(g*c[l]-f*E[j][l]+127*127)%127;c[j]=0;}if(mask==127)return true;}return false;}
void leaf(int sum){if(sum<2||sum>64||(sum&1))return;int d=sum/2,g=d;for(int x:a)g=gcd(g,abs(x));if(g!=1)return;if(a[0]==0&&a[5]==0&&a[6]==1&&a[7]==1)return;
 int W=0,z=0,pts[128];T sig{};tested++;
 for(int x=1;x<128;x++){const int f=x&-x;int y=sums[x^f]+a[__builtin_ctz(f)];sums[x]=y;if(y==d){pts[z++]=x;W+=cw[x];sig[lay[x]]++;}}
 if(W<6485||!rank7(pts,z))return;
 assert(W<=8820);K p{d};copy(a,a+8,p.begin()+1);types[sig].insert(p);
}
void rec(int i,int lo,int sum){if(i==8){leaf(sum);return;}for(int j=lo;j<=14;j++){if(sum+j*(8-i)>64)break;if(sum+j+14*(7-i)<2)continue;a[i]=j;rec(i+1,j,sum+j);}}
int main(){int w[]{660,5,184,243};for(int s=1;s<128;s++){int k=__builtin_popcount(s);lay[s]=min(k,8-k)-1;cw[s]=w[lay[s]];}rec(0,-14,0);long long z=0;for(auto const&[T,V]:types){for(auto x:V){for(int v:T)cout<<v<<" ";for(int v:x)cout<<v<<" ";cout<<"\n";z++;}}cerr<<"sorted primitive candidates "<<tested<<"; near type signatures "<<types.size()<<"; near S8 orbits "<<z<<"\n";assert(types.size()==12);}

~~~~~~


<a id="item-7eac0bcdf497"></a>

### astra_max_plane/seven_14_gram.py

~~~~~~py
"""Exact Gram obstruction for singled-out k5/14 profile: fixed odd 3|5 separator.
Split all odd vertex choices; positive Gram rank implies each even row sign lies in the real span.
Necessary modular kernel via integer cofactors. Enumerate only raw determinant-zero vectors, and match Gram."""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from collections import Counter
import numpy as np
def run():
 P=[x for x in range(1,255)if x.bit_count()<=3 or x.bit_count()==4 and x<128]
 vec={x:np.array([1-2*(x>>j&1)for j in range(8)],dtype=np.int64)for x in P}
 # fixed odd bipartition C, and by its S3xS5 stabilizer singleton representative inside/outside C.
 C=7;U=[x for x in P if x.bit_count()==3];vs=[];even=[x for x in P if x.bit_count()in(2,4)];M=np.array([vec[x]for x in even])
 V={x:sum(1<<j for j,(a,b)in enumerate(combinations(range(8),2))if(x>>a^x>>b)&1)for x in P};B=tuple(combinations(range(8),2))
 def key(x):return sum(1<<(4*j)for j in range(28)if V[x]>>j&1)
 keys={x:key(x)for x in P}
 hits=0;checked=0;rc=Counter()
 for p in [1,8]:
  for a,b in combinations_with_replacement(U,2):
   rows=np.array([vec[x]for x in(C,p,a,b)]);W=rows.T;G=rows@W;det=round(np.linalg.det(G))
   # Compute integral orthogonal projector P0 times det, using independent rows and exakt verify.
   if not det:
    rr=[]
    for v in rows:
     tmp=np.array(rr+[v]);g=tmp@tmp.T
     if round(np.linalg.det(g))!=0:rr.append(v)
    rows=np.array(rr);W=rows.T;G=rows@W;det=round(np.linalg.det(G))
   K=np.rint(np.linalg.inv(G)*det).astype(np.int64);assert det>0 and np.array_equal(G@K,np.eye(len(rows),dtype=np.int64)*det)
   # Exact integer check certifies projector; if rank reduction dropped an independent row the test below catches.
   T=det*np.eye(8,dtype=np.int64)-W@K@rows
   assert all(not np.any(T@vec[x])for x in(C,p,a,b))
   good=[x for x,ok in zip(even,np.all(M@T==0,axis=1))if ok]
   e2=[keys[x]for x in good if x.bit_count()==2];e4=[keys[x]for x in good if x.bit_count()==4]
   rc[len(e2),len(e4)]+=1;checked+=1
   if not e2 or not e4:continue
   tar=5*keys[C]+keys[p]+keys[a]+keys[b];S={sum(y)for y in combinations_with_replacement(e2,4)}
   if any(tar-sum(y)in S for y in combinations_with_replacement(e4,4)):
    print('Feasible Gram',C,p,a,b,good);hits+=1
 print('odd representatives',checked,'possible positive Gram',hits,'size distribution',sorted(rc.items()));return hits
if __name__=='__main__':assert run()==0

~~~~~~


<a id="item-e8fbbc145bac"></a>

### astra_max_plane/seven_14_profiles.py

~~~~~~py
"""Necessary types for a cut-free seven-cube 14-plane 5-cover; integer-only, no sufficiency claim."""
from pathlib import Path
import sys
R=Path(__file__).parent
qs=(8,28,56,35);z=(660,5,184,243);cap=8820
def enum(k=5,m=14):
 t=[tuple(map(int,l.split()[:4]))for l in (R/'seven_layer_spectra.tsv').read_text().splitlines()]
 vals=lambda a:sum(x*y for x,y in zip(a,z))
 t=[a for a in t if sum(a)<64];assert max(map(vals,t))==cap
 budget=cap*m-k*vals(qs);D=sorted([a for a in t if cap-vals(a)<=budget],key=lambda a:cap-vals(a),reverse=True)
 mx=[[max(a[j]for a in D[i:])for j in range(4)]for i in range(len(D))]
 out=[]
 def go(i,r,b,dem,v):
  if i==len(D):
   if not r and max(dem)<=0:out.append(tuple(v))
   return
  if max(x-r*y for x,y in zip(dem,mx[i]))>0:return
  d=cap-vals(D[i]);s=range(min(r,b//d if d else r)+1)if i+1<len(D)else[r]
  for c in s:go(i+1,r-c,b-d*c,tuple(x-c*y for x,y in zip(dem,D[i])),v+[c])
 go(0,m,budget,tuple(k*c for c in qs),[])
 return D,out
if __name__=='__main__':
 D,U=enum();print('types/profiles',len(D),len(U))
 for i,a in enumerate(D):print(i,a,min(u[i]for u in U),max(u[i]for u in U),sum(u[i]>0 for u in U))
 for u in U[:40]:print(u)

~~~~~~


<a id="item-9e3e0dd419eb"></a>

### astra_max_plane/seven_17_cramer.cpp

~~~~~~cpp
// Independent 7D near-facet audit directly over sorted EIGHT augmented coefficients,
// with only Hadamard (14 and 32), no rank databases, seven_orbits file, search solver, or floating point.
#include <array>
#include <numeric>
#include <map>
#include <set>
#include <vector>
#include <cassert>
#include <algorithm>
#include <cstdlib>
#include <iostream>
using namespace std;using T=array<int,4>;using K=array<int,9>;int a[8],sums[128],lay[128],cw[128];long long tested=0;map<T,set<K>> types;
bool rank7(int *hit,int z){int E[7][7]{};int mask=0;for(int h=0;h<z;h++){int c[7]{};for(int j=0;j<7;j++)c[j]=(hit[h]>>j)&1;for(int j=0;j<7;j++){if(!c[j])continue;if(!(mask>>j&1)){copy(c,c+7,E[j]);mask|=1<<j;break;}int f=c[j],g=E[j][j];for(int l=j+1;l<7;l++)c[l]=(g*c[l]-f*E[j][l]+127*127)%127;c[j]=0;}if(mask==127)return true;}return false;}
void leaf(int sum){if(sum<2||sum>64||(sum&1))return;int d=sum/2,g=d;for(int x:a)g=gcd(g,abs(x));if(g!=1)return;if(a[0]==0&&a[5]==0&&a[6]==1&&a[7]==1)return;
 int W=0,z=0,pts[128];T sig{};tested++;
 for(int x=1;x<128;x++){const int f=x&-x;int y=sums[x^f]+a[__builtin_ctz(f)];sums[x]=y;if(y==d){pts[z++]=x;W+=cw[x];sig[lay[x]]++;}}
 if(W<4254||!rank7(pts,z))return;
 assert(W<=8820);K p{d};copy(a,a+8,p.begin()+1);types[sig].insert(p);
}
void rec(int i,int lo,int sum){if(i==8){leaf(sum);return;}for(int j=lo;j<=14;j++){if(sum+j*(8-i)>64)break;if(sum+j+14*(7-i)<2)continue;a[i]=j;rec(i+1,j,sum+j);}}
int main(){int w[]{660,5,184,243};for(int s=1;s<128;s++){int k=__builtin_popcount(s);lay[s]=min(k,8-k)-1;cw[s]=w[lay[s]];}rec(0,-14,0);long long z=0;for(auto const&[T,V]:types){for(auto x:V){for(int v:T)cout<<v<<" ";for(int v:x)cout<<v<<" ";cout<<"\n";z++;}}cerr<<"sorted primitive candidates "<<tested<<"; near type signatures "<<types.size()<<"; near S8 orbits "<<z<<"\n";assert(types.size()==91);}

~~~~~~


<a id="item-10041eb0dd51"></a>

### astra_max_plane/seven_17_edge_graphs.cpp

~~~~~~cpp
// 16 A=(-1,1,1,1), D=1 half-plane, k6=17 cut-free. Enumerate all possible two-element excess graphs by 4-cut congruences.
#include<bits/stdc++.h>
using namespace std; const int E=30;int w[8][8],d[8],sp[8],ed[28][2],T[35],nf=0,ct=0,ct1=0,fin=0;array<int,28>v;vector<array<int,28>>cand;void check(){ct++;memset(d,0,sizeof(d));for(int j=0;j<28;j++){auto [i,k]=ed[j];w[i][k]=w[k][i]=v[j];d[i]+=v[j];d[k]+=v[j];}int tt=0;for(int i=0;i<8;i++){if(d[i]<3||d[i]>15)return;for(int j=i+1;j<8;j++){int c=d[i]+d[j]-2*w[i][j];if(c%4||2*w[i][j]+d[i]+d[j]<12)return;}}ct1++;int cnt[3]{};for(int s:T){int t=0;for(int j=0;j<28;j++){auto [i,k]=ed[j];if(((s>>i)^(s>>k))&1)t+=v[j];}if(t%12||t>=36)return;cnt[t/12]++;}if(cnt[0]>1||cnt[2]-cnt[0]!=15)return;cand.push_back(v);fin++;}
void lift(int j,int r){if(!r){check();return;}if(j==28)return;for(int i=0;i<=r;i++){v[j]+=6*i;lift(j+1,r-i);v[j]-=6*i;}}
void gen(int z,int m,int c){if(z<8){for(int j=m;j<6;j++){sp[z]=j;gen(z+1,j,c);}return;}int t=0;for(int j=0;j<28;j++){auto [i,k]=ed[j];v[j]=(sp[i]+sp[k]+c)%6;t+=v[j];}if(t>E||(E-t)%6)return;nf++;lift(0,(E-t)/6);}
int main(){int n=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){ed[n][0]=i;ed[n++][1]=j;}int z=0;for(int s=0;s<128;s++)if(__builtin_popcount((unsigned)s)==4)T[z++]=s;gen(0,0,0);gen(0,0,1);cerr<<"base sorted residues "<<nf<<" lifted "<<ct<<" pass2 "<<ct1<<" pass4 "<<fin<<"\n";sort(cand.begin(),cand.end());cand.erase(unique(cand.begin(),cand.end()),cand.end());for(auto&v:cand){for(int q:v)cout<<q<<' ';cout<<'\n';}cerr<<"unique labeled after coarsened symmetry "<<cand.size()<<"\n";}

~~~~~~


<a id="item-569e3649a656"></a>

### astra_max_plane/seven_17_no7_harmonic.py

~~~~~~py
"""One exceptional 6-support profile: use E4=0 and quartic pair capacities; ranks exact over F127 is enough for a lower bound."""
from seven_six_paired_fourier import go,T,I4
from itertools import combinations
from collections import Counter
from sympy import Matrix
P=[sum(1<<i for i in u)for u in combinations(range(8),2)];M=Matrix([[(-1)**((s&p).bit_count())for p in P]for s in T]);K=M.T.nullspace();print('even balanced signed pair evaluation rank',M.rank(), 'codim',len(K))
for y,o in go(6):
 ma=[max(s+t for s,t in v)for v in o];assert sum(ma)==15
 n=0
 for i,f in enumerate(ma):
  if f==0:continue
  z=ma.copy();z[i]-=1;v=[[q for q in l if sum(q)==ss]for l,ss in zip(o,z)];assert all(len(q)==1 for q in v);q=[h[0]for h in v];x=[a for a,b in q]+[b for a,b in q];assert sum(x)==14
  V=[8*(6-sum(sum(b[j]for j in range(8)if s>>j&1)==sum(b)//2 for b in y))-3*16+3*sum(z*(-1)**((s&t).bit_count())for z,t in zip(x,I4)) for s in T];
  if not any(vec.dot(Matrix(V))for vec in K):n+=1;print('survive',i)
 print('balanced survivors',n,'/15')

~~~~~~


<a id="item-0658b3c6f775"></a>

### astra_max_plane/seven_byte_price.cpp

~~~~~~cpp
#include<cstdint>
extern "C" void seven_price(int n,const uint8_t *a,const int32_t *tbl,int32_t *out){for(int j=0;j<n;j++){int s=0;for(int i=0;i<16;i++)s+=tbl[i*256+a[j*16+i]];out[j]=s;}}

~~~~~~


<a id="item-4ef6aac5e4b3"></a>

### astra_max_plane/seven_crossover.cpp

~~~~~~cpp
// Constructive crossover: retain common planes, repartition remainder of two relabeled near covers.
// Every success verified on original seven-cube; no exclusions inferred from capped search.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;struct H{U l,h;array<int,9>c;};vector<H>A;map<array<int,9>,int> id;vector<vector<int>> bases;int k,m;vector<int>sol;inline int pc(U m){return __builtin_popcountll(m);}bool hit(int i,int p){return((p<64?A[i].l:A[i].h)>>(p%64))&1;}
struct E{array<unsigned,128>row;array<int,128>b;vector<int>o;int lim=4000,nd=0;unsigned OK=0;bool rec(unsigned yes,unsigned no,int req){if(++nd>lim)return false;unsigned free=(unsigned(-1)>>(32-o.size()))&~(yes|no);int y=pc(yes),z=pc(free);if(y>req||z+y<req)return false;
 int bt=-1,bm=-1;for(;;){unsigned force=0;int tt=999;bt=-1;for(int p=1;p<128;p++){int q=b[p]-pc(yes&row[p]);if(q<=0)continue;unsigned a=free&row[p];int h=pc(a);if(q>h)return false;if(q==h){force|=a;continue;}int score=2*h-q;if(score<tt){tt=score;bt=p;}}if(!force)break;yes|=force;free&=~force;y=pc(yes);if(y>req)return false;}
 if(bt<0){while(pc(yes)<req){if(!free)return false;unsigned g=free&-free;yes|=g;free^=g;}OK=yes;return true;}
 if(pc(yes)==req)return false;unsigned h=free&row[bt];int u=-1,v=-999;while(h){unsigned g=h&-h;int j=__builtin_ctz(g);h^=g;int s=0;for(int p=1;p<128;p++)if((row[p]&g)&&b[p]>pc(yes&row[p]))s+=2+8/(1+pc(row[p]&free));if(s>v){v=s;u=j;}}
 if(rec(yes|(1u<<u),no,req))return true;return rec(yes,no|(1u<<u),req);}
};
int main(int ac,char**av){k=atoi(av[1]);m=atoi(av[2]);int threshold=atoi(av[3]);H x;while(cin>>x.l>>x.h){for(int&v:x.c)cin>>v;id[x.c]=A.size();A.push_back(x);}for(int t=6;t<ac;t++){ifstream f(av[t]);int z;f>>z;vector<int>v;while(f>>x.c[0]){for(int i=1;i<=8;i++)f>>x.c[i];if(!id.count(x.c))return 2;v.push_back(id[x.c]);}assert(v.size()==m);bases.push_back(v);}int trials=0;mt19937 rng(atoi(av[5]));vector<array<int,8>>per;array<int,8>p; iota(p.begin(),p.end(),0);do{per.push_back(p);}while(next_permutation(p.begin(),p.end()));shuffle(per.begin(),per.end(),rng);auto output=av[4];vector<int>cnt(A.size());int best=0;for(auto&p:per){for(auto&V:bases){vector<int>W;for(int i:V){auto v=A[i].c,pr=v;for(int j=0;j<8;j++)v[j+1]=pr[1+p[j]];W.push_back(id.at(v));}for(auto&U:bases){fill(cnt.begin(),cnt.end(),0);for(int i:W)cnt[i]++;vector<int>C,J;E e;for(int i:U){if(cnt[i]){cnt[i]--;C.push_back(i);}else e.o.push_back(i);}int nc=C.size();if(nc<threshold||nc==m||e.o.size()*2>30)continue;for(int i:W)if(cnt[i]){cnt[i]--;e.o.push_back(i);}fill(e.row.begin(),e.row.end(),0);for(int p=1;p<128;p++){int need=k;for(int i:C)need-=hit(i,p);e.b[p]=need;for(int j=0;j<int(e.o.size());j++)if(hit(e.o[j],p))e.row[p]|=1u<<j;}trials++;e.lim=1000;if(e.rec(0,0,m-nc)){vector<int>Z=C;for(int i=0;i<int(e.o.size());i++)if(e.OK>>i&1)Z.push_back(e.o[i]);assert(Z.size()==m);for(int p=1;p<128;p++){int t=0;for(int i:Z)t+=hit(i,p);assert(t>=k);}ofstream f(output);f<<"0\n";for(int i:Z){for(int z:A[i].c)f<<z<<" ";f<<"\n";}cerr<<"YES "<<k<<" "<<m<<" trials "<<trials<<" common "<<nc<<"\n";return 0;}}}if(trials>0&&trials%10000==0)cerr<<"trials "<<trials<<"\n";}cerr<<"done "<<trials<<"\n";}

~~~~~~


<a id="item-b46457207b32"></a>

### astra_max_plane/seven_cut_count_profiles.py

~~~~~~py
"""Symmetrized row incidence relative to a prescribed simple cut graph: heuristics discover duals,
integer subset counts alone certify. First case: one cut, S6 x S2 orbit compression."""
import itertools,numpy as np,warnings,json,sys
from collections import defaultdict,Counter
from pathlib import Path
from math import comb
from scipy.optimize import linprog
warnings.filterwarnings('ignore');P=Path(__file__).parent
@__import__('functools').cache
def feat(w):
 # x7 fixed=0, merged pair labels 6,7. Swap endpoints sends t to 6-t in separated section.
 d=sum(w)//2;s=[0]
 for a in w[:6]:s+=[q+a for q in s]
 f=[0]*10
 for z,q in enumerate(s):
  k=z.bit_count()
  if q==d and k:f[k-1]+=1
  if q+w[6]==d:f[6+min(k,6-k)]+=1
 return tuple(f)
def get():
 V=defaultdict(list)
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]+['2\t0 0 0 0 0 1 1 2\t0\t0']:
  d,v,*_=l.split('\t');a=tuple(map(int,v.split()));d=int(d);
  if a==(0,)*6+(1,1):continue
  for i,j in {tuple(sorted(v))for v in itertools.combinations(a,2)}:
   r=list(a);r.remove(i);r.remove(j);w=tuple(r)+(i,j);V[feat(w)].append(w)
 return V
q=np.array([comb(6,i)for i in range(1,7)]+[2,12,30,20]);dem=q*np.array([6]*6+[5]*4)
if __name__=='__main__':
 V=get();lst=sorted(V);A=np.array(lst);y=linprog(-dem,A_ub=A,b_ub=np.ones(len(A)),options=dict(threads=1));print('all shapes',sum(map(len,V.values())),'classes',len(V),'LPm',-y.fun,'weights',y.x,flush=True)
 for scale in [1000,10000,1000000]:
  d=np.rint(y.x*scale).astype(int);c=A@d;M=max(c);b=16*M-d@dem;I=np.where(c>=M-b)[0];print('scale',scale,'budget',b,'cap',M,'remain',len(I),'count candidates',sum(len(V[lst[i]])for i in I));print('dom freq high',sorted(Counter(sum(t)for t in [lst[i]for i in I]).items()));print('y',d.tolist());

~~~~~~


<a id="item-fed0688e4cbd"></a>

### astra_max_plane/seven_cut_graphs.cpp

~~~~~~cpp
// Enumerate unlabelled simple cut graphs <=8 vertices by last-vertex deletion and degree/refined-color canonicalization.
// Cuts of candidate G are distinct since f(6,6)=16. All partition tests are rigorous necessary conditions.
#include<bits/stdc++.h>
using namespace std;using U=unsigned;int B[8][8],N,comb_[8][8];int gp(int i,int j,int n){if(i>j)swap(i,j);return i*(2*n-i-1)/2+j-i-1;}
U canon(U x,int n){int w[8][8]{},cl[8]{};for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)w[i][j]=w[j][i]=x>>gp(i,j,n)&1;
 for(int t=0;t<n;t++){vector<pair<vector<int>,int>> h;for(int i=0;i<n;i++){vector<int>v{cl[i]};vector<int>z;for(int j=0;j<n;j++)if(w[i][j])z.push_back(cl[j]);sort(z.begin(),z.end());v.push_back(z.size());for(int k:z)v.push_back(k);h.push_back({v,i});}sort(h.begin(),h.end());int b=0;int nc[8];for(int i=0;i<n;i++){b+=i>0&&h[i].first!=h[i-1].first;nc[h[i].second]=b;}bool eq=equal(cl,cl+n,nc);copy(nc,nc+n,cl);if(eq)break;}
 vector<vector<int>> part(*max_element(cl,cl+n)+1);for(int i=0;i<n;i++)part[cl[i]].push_back(i);U best=~0u;vector<int>order;
 function<void(int)>seq=[&](int i){if(i<(int)part.size()){auto &v=part[i];do{for(int p:v)order.push_back(p);seq(i+1);for(int p:v)order.pop_back();}while(next_permutation(v.begin(),v.end()));}else{U t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)t|=w[order[i]][order[j]]<<gp(i,j,n);best=min(best,t);}};seq(0);return best;}
vector<pair<U,int>>parts;vector<int>blocks;void gen(int i){if(i==8){int r=blocks.size();if(r<2||r>7)return;int fs[]={0,0,6,9,11,13,14,16};U mask=0;for(int b:blocks)for(int j=0;j<8;j++)for(int l=j+1;l<8;l++)if((b>>j&1)&&(b>>l&1))mask|=1u<<gp(j,l,8);parts.push_back({mask,17-fs[r]});return;}for(int j=0;j<(int)blocks.size();j++){blocks[j]|=1<<i;gen(i+1);blocks[j]^=1<<i;}blocks.push_back(1<<i);gen(i+1);blocks.pop_back();}
int main(){set<U>S{0};for(int n=2;n<=8;n++){set<U>Z;for(U x:S)for(int a=0;a<1<<(n-1);a++){U nd=0;for(int i=0;i<n-1;i++){nd|=U((a>>i)&1)<<gp(i,n-1,n);for(int j=i+1;j<n-1;j++)nd|=((x>>gp(i,j,n-1))&1)<<gp(i,j,n);}Z.insert(canon(nd,n));}S=move(Z);cerr<<n<<' '<<S.size()<<"\n";}assert(S.size()==12346);gen(0);map<int,int>cnt,tri;for(U x:S){int p=__builtin_popcount(x);if(!p||p>17)continue;bool ok=true;for(auto[m,t]:parts)if(__builtin_popcount(m&x)>t){ok=false;break;}if(!ok)continue;int k=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int l=j+1;l<8;l++){int m=(1<<gp(i,j,8))|(1<<gp(i,l,8))|(1<<gp(j,l,8));k+=(x&m)==m;}cnt[p]++;tri[p]+=(k>0);cout<<x<<' '<<p<<' '<<k<<'\n';}for(auto[p,v]:cnt)cerr<<p<<":"<<v<<"("<<tri[p]<<") ";cerr<<"\n";}

~~~~~~


<a id="item-47a14ef26a42"></a>

### astra_max_plane/seven_cut_graphs_k7.cpp

~~~~~~cpp
// Enumerate unlabelled simple cut graphs <=8 vertices by last-vertex deletion and degree/refined-color canonicalization.
// Cuts of candidate G are distinct since f(6,6)=16. All partition tests are rigorous necessary conditions.
#include<bits/stdc++.h>
using namespace std;using U=unsigned;int B[8][8],N,comb_[8][8];int gp(int i,int j,int n){if(i>j)swap(i,j);return i*(2*n-i-1)/2+j-i-1;}
U canon(U x,int n){int w[8][8]{},cl[8]{};for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)w[i][j]=w[j][i]=x>>gp(i,j,n)&1;
 for(int t=0;t<n;t++){vector<pair<vector<int>,int>> h;for(int i=0;i<n;i++){vector<int>v{cl[i]};vector<int>z;for(int j=0;j<n;j++)if(w[i][j])z.push_back(cl[j]);sort(z.begin(),z.end());v.push_back(z.size());for(int k:z)v.push_back(k);h.push_back({v,i});}sort(h.begin(),h.end());int b=0;int nc[8];for(int i=0;i<n;i++){b+=i>0&&h[i].first!=h[i-1].first;nc[h[i].second]=b;}bool eq=equal(cl,cl+n,nc);copy(nc,nc+n,cl);if(eq)break;}
 vector<vector<int>> part(*max_element(cl,cl+n)+1);for(int i=0;i<n;i++)part[cl[i]].push_back(i);U best=~0u;vector<int>order;
 function<void(int)>seq=[&](int i){if(i<(int)part.size()){auto &v=part[i];do{for(int p:v)order.push_back(p);seq(i+1);for(int p:v)order.pop_back();}while(next_permutation(v.begin(),v.end()));}else{U t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)t|=w[order[i]][order[j]]<<gp(i,j,n);best=min(best,t);}};seq(0);return best;}
vector<pair<U,int>>parts;vector<int>blocks;void gen(int i){if(i==8){int r=blocks.size();if(r<2||r>7)return;int fs[]={0,0,7,11,13,15,17,18};U mask=0;for(int b:blocks)for(int j=0;j<8;j++)for(int l=j+1;l<8;l++)if((b>>j&1)&&(b>>l&1))mask|=1u<<gp(j,l,8);parts.push_back({mask,19-fs[r]});return;}for(int j=0;j<(int)blocks.size();j++){blocks[j]|=1<<i;gen(i+1);blocks[j]^=1<<i;}blocks.push_back(1<<i);gen(i+1);blocks.pop_back();}
int main(){set<U>S{0};for(int n=2;n<=8;n++){set<U>Z;for(U x:S)for(int a=0;a<1<<(n-1);a++){U nd=0;for(int i=0;i<n-1;i++){nd|=U((a>>i)&1)<<gp(i,n-1,n);for(int j=i+1;j<n-1;j++)nd|=((x>>gp(i,j,n-1))&1)<<gp(i,j,n);}Z.insert(canon(nd,n));}S=move(Z);cerr<<n<<' '<<S.size()<<"\n";}assert(S.size()==12346);gen(0);map<int,int>cnt,tri;for(U x:S){int p=__builtin_popcount(x);if(!p||p>19)continue;bool ok=true;for(auto[m,t]:parts)if(__builtin_popcount(m&x)>t){ok=false;break;}if(!ok)continue;int k=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int l=j+1;l<8;l++){int m=(1<<gp(i,j,8))|(1<<gp(i,l,8))|(1<<gp(j,l,8));k+=(x&m)==m;}cnt[p]++;tri[p]+=(k>0);cout<<x<<' '<<p<<' '<<k<<'\n';}for(auto[p,v]:cnt)cerr<<p<<":"<<v<<"("<<tri[p]<<") ";cerr<<"\n";}

~~~~~~


<a id="item-490075a7c834"></a>

### astra_max_plane/seven_cut_graphs_k8.cpp

~~~~~~cpp
// Enumerate unlabelled simple cut graphs <=8 vertices by last-vertex deletion and degree/refined-color canonicalization.
// Cuts of candidate G are distinct since f(6,6)=16. All partition tests are rigorous necessary conditions.
#include<bits/stdc++.h>
using namespace std;using U=unsigned;int B[8][8],N,comb_[8][8];int gp(int i,int j,int n){if(i>j)swap(i,j);return i*(2*n-i-1)/2+j-i-1;}
U canon(U x,int n){int w[8][8]{},cl[8]{};for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)w[i][j]=w[j][i]=x>>gp(i,j,n)&1;
 for(int t=0;t<n;t++){vector<pair<vector<int>,int>> h;for(int i=0;i<n;i++){vector<int>v{cl[i]};vector<int>z;for(int j=0;j<n;j++)if(w[i][j])z.push_back(cl[j]);sort(z.begin(),z.end());v.push_back(z.size());for(int k:z)v.push_back(k);h.push_back({v,i});}sort(h.begin(),h.end());int b=0;int nc[8];for(int i=0;i<n;i++){b+=i>0&&h[i].first!=h[i-1].first;nc[h[i].second]=b;}bool eq=equal(cl,cl+n,nc);copy(nc,nc+n,cl);if(eq)break;}
 vector<vector<int>> part(*max_element(cl,cl+n)+1);for(int i=0;i<n;i++)part[cl[i]].push_back(i);U best=~0u;vector<int>order;
 function<void(int)>seq=[&](int i){if(i<(int)part.size()){auto &v=part[i];do{for(int p:v)order.push_back(p);seq(i+1);for(int p:v)order.pop_back();}while(next_permutation(v.begin(),v.end()));}else{U t=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)t|=w[order[i]][order[j]]<<gp(i,j,n);best=min(best,t);}};seq(0);return best;}
vector<pair<U,int>>parts;vector<int>blocks;void gen(int i){if(i==8){int r=blocks.size();if(r<2||r>7)return;int fs[]={0,0,8,12,15,17,19,21};U mask=0;for(int b:blocks)for(int j=0;j<8;j++)for(int l=j+1;l<8;l++)if((b>>j&1)&&(b>>l&1))mask|=1u<<gp(j,l,8);parts.push_back({mask,22-fs[r]});return;}for(int j=0;j<(int)blocks.size();j++){blocks[j]|=1<<i;gen(i+1);blocks[j]^=1<<i;}blocks.push_back(1<<i);gen(i+1);blocks.pop_back();}
int main(){set<U>S{0};for(int n=2;n<=8;n++){set<U>Z;for(U x:S)for(int a=0;a<1<<(n-1);a++){U nd=0;for(int i=0;i<n-1;i++){nd|=U((a>>i)&1)<<gp(i,n-1,n);for(int j=i+1;j<n-1;j++)nd|=((x>>gp(i,j,n-1))&1)<<gp(i,j,n);}Z.insert(canon(nd,n));}S=move(Z);cerr<<n<<' '<<S.size()<<"\n";}assert(S.size()==12346);gen(0);map<int,int>cnt,tri;for(U x:S){int p=__builtin_popcount(x);if(!p||p>22)continue;bool ok=true;for(auto[m,t]:parts)if(__builtin_popcount(m&x)>t){ok=false;break;}if(!ok)continue;int k=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int l=j+1;l<8;l++){int m=(1<<gp(i,j,8))|(1<<gp(i,l,8))|(1<<gp(j,l,8));k+=(x&m)==m;}cnt[p]++;tri[p]+=(k>0);cout<<x<<' '<<p<<' '<<k<<'\n';}for(auto[p,v]:cnt)cerr<<p<<":"<<v<<"("<<tri[p]<<") ";cerr<<"\n";}

~~~~~~


<a id="item-6b047b461ac0"></a>

### astra_max_plane/seven_cutless_period.py

~~~~~~py
"""Compute genuine positive uniform covers at the sharp non-cut maximal fractional optimum."""
from seven_small_search import per, R
from seven_round_search_many import group
import numpy as np
from fractions import Fraction as F
from scipy.optimize import milp,Bounds,LinearConstraint
from collections import Counter
import json,sys,warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
rep=[(1,(-2,-2,1,1,1,1,1,1)),(1,(-1,-1,-1,1,1,1,1,1)),(1,(-1,0,0,0,0,1,1,1)),(2,(0,0,0,0,1,1,1,1))]
def matrix(g):
 if g.startswith('Y'):
  from itertools import permutations, product
  off=0;blocks=[]
  for dig in g[1:]:
   n=int(dig);blocks.append(list(permutations(range(off,off+n))));off+=n
  assert off==8;G={sum(v,())for v in product(*blocks)}
 else:G=group(g)
 X=[];R0=[];U=set(range(1,128))
 while U:
  s=min(U);X.append(s);U-={min(y:=sum(1<<p[j]for j in range(8)if s>>j&1),255^y)for p in G}
 pts=np.array([[s>>j&1 for j in range(8)]for s in X],dtype=int);W=[]
 for d,a in rep:
  S=set(per(a))
  while S:
   v=min(S);O=sorted({tuple(v[j]for j in p)for p in G});S-=set(O);W.append((pts@np.array(O).T==d).sum(axis=1));R0.append((d,O))
 return np.array(W).T,R0
def run(g,q,t):
 A,O=matrix(g);k=8820*q
 bz=[float(q*v)for v in (F(1455,28),F(834,56),F(19220,280),F(2720,70))]
 b=np.array([int(bz[i])for d,Q in O for i,(dd,ss)in enumerate(rep)if dd==d and sorted(Q[0])==list(ss)]);assert len(b)==len(O)
 y=k-A@b;h=A.shape[1];res=milp(np.zeros(h),integrality=np.ones(h),bounds=Bounds(np.maximum(-30,-b),30),constraints=LinearConstraint(A,y,y),options=dict(time_limit=t,threads=1,mip_rel_gap=1.,presolve=True))
 if res.x is None:return print('none',g,q,res.status,A.shape,flush=True)
 u=np.rint(res.x).astype(int)+b;assert min(u)>=0 and np.all(A@u==k);C=[dict(den=d,normal=a[:7],mult=int(c))for (d,O1),c in zip(O,u)if c for a in O1]
 v=[sum(z['mult']for z in C if sum(w for j,w in enumerate(z['normal'])if s>>j&1)==z['den'])for s in range(128)];assert v==[0]+[k]*127 and sum(z['mult']for z in C)==24229*q
 (R/'certificate_examples'/('cutless7_first_q%02d_%s.json'%(q,g))).write_text(json.dumps(dict(k=k,m=24229*q,group=g,planes=C),separators=(',',':'))+'\n')
 print('YES',g,q,k,len(C),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))

~~~~~~


<a id="item-5aa4e4f88461"></a>

### astra_max_plane/seven_cutoff.py

~~~~~~py
"""Arithmetic sharp coverage period using actual 7D primitive witnesses, allowing only no-carry composition.
Where binary symmetric anchor witnesses are claimed, every multiplicity is computed by finite differences.
"""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json
r=Path(__file__).parent/'certificate_examples'
def abc(k):
 h=[0]+[-(-k//t)for t in range(1,8)];x={t:sum((-1)**i*comb(t-1,i)*h[7-t+1+i]for i in range(t))for t in range(1,8)}
 if min(x.values())<0:return None
 m=sum(comb(7,t)*v for t,v in x.items());assert m==sum(h)
 return m
def go():
 C={0:(0,'zero'),1:(393,'393')};B={}
 def add(k,m,label):
  j=140*m-363*k
  if 0<=j<140 and (j not in C or k<C[j][0]):C[j]=(k,label)
 for k in range(1,2201):
  m=abc(k)
  if m:add(k,m,'binary')
 add(7*51,51+7*125,'six51')
 for f in r.glob('seven_round_*.json'):
  j=json.loads(f.read_text());add(j['k'],j['m'],f.name)
 for f in r.glob('seven_singledefect_*.json'):
  j=json.loads(f.read_text());add(j['k'],j['m'],f.name)
 for f in r.glob('one_tight_raw_n7.json'):
  j=json.loads(f.read_text());add(j['k'],j['size'],f.name)
 for j in range(1,140):
  for x in range(1,j):
   if x in C and j-x in C:
    a,b=C[x][0],C[j-x][0]
    if j not in C or a+b<C[j][0]:C[j]=(a+b,('sum',x,j-x))
 top=sorted(((k,j,why)for j,(k,why)in C.items()),reverse=True)
 print('uniform guaranteed k >=',top[0][0]-139,'top',top[:5],'base useful',[(j,k)for j,(k,v)in C.items()if not isinstance(v,tuple)])
 return C
if __name__=='__main__':go()

~~~~~~


<a id="item-26087bcc0767"></a>

### astra_max_plane/seven_cutoff_pack.py

~~~~~~py
"""Pack the real positive leaves and no-rounding addition recipes in a single 7D certificate.
Only one dot-product verifier is needed to accept it.
"""
from fractions import Fraction as F
from math import comb
from collections import Counter
import json,sys
from pathlib import Path
from seven_cutoff import go
R=Path(__file__).parent/'certificate_examples'
def binary(k):
 h=[0]+[-(-k//t)for t in range(1,8)];xt={t:sum((-1)**i*comb(t-1,i)*h[7-t+1+i]for i in range(t))for t in range(1,8)}
 assert min(xt.values())>=0
 return {tuple((s>>i)&1 for i in range(7)):xt[s.bit_count()]for s in range(1,128)if xt[s.bit_count()]}
def load(n):
 J=json.loads((R/n).read_text());return {tuple(a['normal']):a.get('mult',a.get('multiplicity'))for a in J['planes']}
def build():
 C=go();sources={};atoms=Counter()
 for j,(k,x)in sorted(C.items()):
  if isinstance(x,tuple):continue
  if x=='zero':a={}
  elif x=='binary':a=binary(k)
  elif x=='393':a=load('tight_cyclic_7_393_g0.json')
  elif x=='six51':
   S=json.loads((R.parent.parent/'astra_cube6'/'cert-51-0.json').read_text());a=Counter()
   for c,t in S.items():
    v=tuple(1-int(i)for i in c[:6])
    for i in range(7):a[v[:i]+(0,)+v[i:]]+=t
   a[(1,)*7]+=51
  else:a=load(x)
  assert sum(a.values())*140==363*k+j
  sources[j]=a;atoms.update(a)
 period=load('first_period_n7_k140.json');atoms.update(period)
 normals=sorted(atoms);ID={v:i for i,v in enumerate(normals)}
 def packed(a):return [[ID[v],c]for v,c in sorted(a.items())]
 cases=[]
 for j,(k,x)in sorted(C.items()):
  row=dict(j=j,k=k)
  if j in sources:row['weights']=packed(sources[j])
  else:row['add']=list(x[1:])
  cases.append(row)
 out=dict(dimension=7,threshold=max(k for k,x in C.values())-139,normals=normals,period=packed(period),cases=cases)
 (R/'seven_eventual_raw_certificate.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('packed leaves',len(sources),'unique planes',len(normals),'threshold',out['threshold'])
if __name__=='__main__':build()

~~~~~~


<a id="item-cd2fef92be48"></a>

### astra_max_plane/seven_export_heuristic.py

~~~~~~py
"""Recheck a plane candidate independent of construction. Accept and export only actual geometric covers."""
from pathlib import Path
import sys,json
from collections import Counter
R=Path(__file__).parent
def export(k,m,f):
 lines=Path(f).read_text().splitlines();assert lines[0]=='0'and len(lines)==m+1;C=Counter(tuple(map(int,l.split()))for l in lines[1:])
 assert all(len(a)==9 and a[0]>0 and sum(a[1:])==a[0]*2 for a in C)
 h=[sum(c for a,c in C.items() if sum(a[j+1]for j in range(7)if x>>j&1)==a[0])for x in range(128)]
 assert h[0]==0 and min(h[1:])>=k and sum(C.values())==m
 D=dict(n=7,k=k,m=m,planes=[dict(den=a[0],normal=a[1:8],mult=c)for a,c in sorted(C.items())])
 (R/'certificate_examples'/('small7_k%d_m%d_native.json'%(k,m))).write_text(json.dumps(D,separators=(',',':'))+'\n')
 print(k,m,sorted(Counter(h[1:]).items()),sorted(C.items()))
if __name__=='__main__':export(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

~~~~~~


<a id="item-683d605455b3"></a>

### astra_max_plane/seven_five_replay.py

~~~~~~py
"""Proof verifier f(7,5)=15 without an optimization solver; standard library only.
Input raw near-plane records regenerated by seven_14_cramer.cpp; directly recompute spectra and Fourier obstructions."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter
import json,sys
D=Path(__file__).parent
q=(8,28,56,35);w=(660,5,184,243);cap=8820
cuts=range(1,128);allx=range(128)
def layer(x):return min(x.bit_count(),8-x.bit_count())
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def points(a,d):return [s for s in cuts if sum(c for j,c in enumerate(a[:7])if s>>j&1)==d]
def sig(h):return tuple(sum(layer(s)==t for s in h)for t in range(1,5))
def enum(D):
 budget=cap*14-5*dot(w,q);assert budget==2335
 D=sorted(D,key=lambda a:cap-dot(a,w),reverse=True);mx=[[max(a[j]for a in D[i:])for j in range(4)]for i in range(len(D))];out=[]
 def go(i,r,b,dem,v):
  if i==len(D):
   if not r and max(dem)<=0:out.append(tuple(v))
   return
  if max(x-r*y for x,y in zip(dem,mx[i]))>0:return
  d=cap-dot(D[i],w);s=range(min(r,b//d if d else r)+1)if i+1<len(D)else[r]
  for c in s:go(i+1,r-c,b-d*c,tuple(x-c*y for x,y in zip(dem,D[i])),v+[c])
 go(0,14,budget,tuple(5*c for c in q),[]);return D,out
def even_span_test():
 # For up to five +/-1 rows, every minor abs <= 5^(5/2)<127, so mod-127 and real rank agree.
 P=127;sign={x:tuple(1-2*(x>>j&1)for j in range(8))for x in range(256)}
 def red(v,B):
  v=list(v)
  for i,u in B:
   if v[i]:h=v[i];v=[(x-h*y)%P for x,y in zip(v,u)]
  return v
 def span(U):
  B=[]
  for x in U:
   v=red(sign[x],B);j=next((i for i,c in enumerate(v)if c),8)
   if j<8:
    d=pow(v[j],-1,P);B.append((j,tuple((u*d)%P for u in v)));B.sort()
  return B
 U=[x for x in range(256)if x.bit_count()==3];ev=[x for x in cuts if layer(x)==4];stats=Counter()
 for s in [1,8]:
  for a,b in combinations_with_replacement(U,2):
   B=span([7,s,a,b]);z=sum(not any(red(sign[x],B))for x in ev);stats[z]+=1
 assert stats=={0:3165,1:27};return stats
def run(path):
 excess={(0,12,8,1),(1,8,3,1),(0,0,0,5),(1,4,2,4)};F={}
 for l in path.read_text().splitlines():
  h=tuple(map(int,l.split()));s=h[:4];d=h[4];a=h[5:];assert len(a)==8 and sum(a)==2*d and tuple(sorted(a))==a and sig(points(a,d))==s
  F.setdefault(s,[]).append((d,a))
 assert len(F)==12;D,U=enum(F);assert len(U)==4
 vals=[]
 for u in U:
  e=tuple(sum(x*a[j]for x,a in zip(u,D))-5*q[j]for j in range(4));assert e in excess
  H=[]
  for ct,C in zip(u,D):
   if ct:assert len(F[C])==1;H+=F[C]*ct
  vals.append(e)
  size=Counter(sum(c!=0 for c in a)for d,a in H)
  if size[6]:
   assert size[8]==0 and e[1]+e[3]<20
   for d,a in H:
    p=points(a,d);full=[i for i,c in enumerate(a)if c];assert len(full) in(4,6)
    if len(full)==6:assert sum((-1)**sum(s>>i&1 for i in full)for s in p)==-40
  else:
   assert size=={8:2,4:12} and e==(1,4,2,4)
   v=[(a,points(a,d))for d,a in H if all(a)]
   assert sorted(a for a,p in v)==[(-1,-1,-1,1,1,1,1,1),(1,)*8]
   for i,j in combinations(range(8),2):
    c=sum((-1)**sum(s>>h&1 for h in range(8)if h!=i and h!=j)for _,p in v for s in p)
    assert c==(-10 if (i<3)!=(j<3)else 0)
  print('14-plane profile',dict(size),'excess by layers',e)
 assert set(vals)==excess;print('possible balanced sign vectors in positive Gram support (counts):',dict(even_span_test()))
 J=json.loads((D0/'certificate_examples/small7_k5_m15_native.json').read_text());C=Counter()
 for h in J['planes']:
  assert h['den']>0 and type(h['mult'])is int and h['mult']>0 and len(h['normal'])==7
  for s in points(h['normal'],h['den']):C[s]+=h['mult']
 assert sum(h['mult']for h in J['planes'])==15 and len(C)==127 and min(C.values())==5 and C[0]==0
 print('15 genuine planes, original 127 incidences',dict(sorted(Counter(C.values()).items())),'f(7,5)=15, conditional only on f(6,5)=14')
D0=D
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else D/'verification_logs/seven14_cramer_types.txt')

~~~~~~


<a id="item-2b2e8ebd6eb0"></a>

### astra_max_plane/seven_fixed_graph_search.py

~~~~~~py
"""Positive-only 17-plane refinements. Float LP pricing is a heuristic; only native witnesses are reportable."""
import numpy as np,sys,json,warnings
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from collections import Counter
from pathlib import Path
warnings.filterwarnings('ignore')
P=Path(__file__).parent;A=[];O=[]
for l in (P/'seven_ls_pool.tsv').read_text().splitlines():
 m,n,d,*a=map(int,l.split());Z=m+n*(1<<64)
 if Z.bit_count()==64:continue
 A.append([((Z>>j)&1)for j in range(1,128)]);O.append((d,a))
A=np.array(A).T
def go(f,mv,sec,rng):
 J=[tuple(map(int,l.split()[1:]))for l in Path(f).read_text().splitlines()[1:]]
 G=[a for a in J if a.count(1)==2 and a.count(0)==6]
 if mv:
  gid=(rng.integers(len(G)));G.pop(gid)
  if mv==2:
   while True:
    v=np.zeros(8,dtype=int);v[rng.choice(8,2,replace=False)]=1;v=tuple(map(int,v))
    if v not in G:G.append(v);break
 graph=sorted(G);d=np.array([6-sum(sum(x for i,x in enumerate(a[:7])if s>>i&1)==1 for a in G)for s in range(1,128)]);t=17-len(G)
 r=linprog(np.ones(len(O)),A_ub=-A,b_ub=-d,options=dict(threads=1));l=r.fun
 if l>t+1e-5: return 'lp'
 W=np.flatnonzero(A.T@(-r.ineqlin.marginals)>1-(t-l)-1e-7);B=np.vstack([A[:,W],np.ones(len(W))]);z=milp(np.zeros(len(W)),integrality=np.ones(len(W)),bounds=Bounds(0,t),constraints=LinearConstraint(B,list(d)+[t],[np.inf]*127+[t]),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.))
 if z.x is None:return z.status
 x=np.rint(z.x).astype(int);assert (A[:,W]@x>=d).all()and sum(x)==t
 C=[dict(den=1,normal=a[:7],mult=1)for a in G]+[dict(den=O[j][0],normal=O[j][1][:7],mult=int(u))for j,u in zip(W,x)if u]
 H=[sum(r['mult']for r in C if sum(v for i,v in enumerate(r['normal'])if s>>i&1)==r['den'])for s in range(128)];assert H[0]==0 and min(H[1:])>=6
 (P/'certificate_examples'/'small7_k6_m17_fixedgraph.json').write_text(json.dumps(dict(k=6,m=17,n=7,planes=C),separators=(',',':'))+'\n');print('YES 17/6',flush=True);return 'YES'
if __name__=='__main__':
 rng=np.random.default_rng(int(sys.argv[2]));print('base',go(sys.argv[1],0,15,rng),flush=True)
 for it in range(40):
  st=go(sys.argv[1],1+(it%2),4,rng)
  if st=='YES':break

~~~~~~


<a id="item-d70f15c7998f"></a>

### astra_max_plane/seven_fixed_unit_fiber.py

~~~~~~py
"""Targeted positive real cover with arbitrary fixed simple cut graph; solve only high-unit candidates and verify natively."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import sys,numpy as np,json,random,warnings
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
warnings.filterwarnings('ignore');P=Path(__file__).parent
Q=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int8);edges=list(combinations(range(8),2));ca=np.array([[int(i in e)for i in range(8)]for e in edges]);cut=(Q@ca.T==1)
def make(h):
 L=[]
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,v,c,w=l.split('\t');v=tuple(map(int,v.split()));d=int(d)
  if int(w)<h or sorted(v)==[0]*6+[1,1]:continue
  L.extend((d,u)for u in sorted(set(permutations(v))))
 A=(Q@np.array([v for d,v in L],dtype=np.int16).T==np.array([d for d,v in L]));return L,A.astype(np.uint8)
def go(g,k,m,L,A,sec,rng):
 fix=[j for j in range(28)if g>>j&1];t=m-len(fix);req=np.maximum(0,k-cut[:,fix].sum(axis=1));r=linprog(np.ones(A.shape[1]),A_ub=-A.astype(float),b_ub=-req,options=dict(threads=1));
 if not r.success or r.fun>t+1e-7:return 'lp'
 p=-r.ineqlin.marginals;score=p@A;J=np.flatnonzero(score>=r.fun-t+1-1e-6); B=np.vstack([A[:,J],np.ones(len(J))]);y=[*req,t];u=[np.inf]*127+[t];z=milp(rng.random(len(J))*.01,integrality=np.ones(len(J)),bounds=Bounds(0,t),constraints=LinearConstraint(B,y,u),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.,random_seed=g%12345));
 if z.x is None:return f'{len(J)} {r.fun:.4f} {z.status}'
 x=np.rint(z.x).astype(int);assert np.all(B@x>=y)and x.sum()==t;C=[dict(den=1,mult=1,normal=ca[j,:7].tolist())for j in fix]+[dict(den=L[j][0],normal=list(L[j][1][:7]),mult=int(c))for j,c in zip(J,x)if c];V=[sum(a['mult']for a in C if sum(v for i,v in enumerate(a['normal'])if s>>i&1)==a['den'])for s in range(128)];assert V[0]==0 and min(V[1:])>=k;s=dict(k=k,m=m,n=7,g=g,planes=C);(P/'certificate_examples'/f'small7_k{k}_m{m}_unitfiber.json').write_text(json.dumps(s,separators=(',',':'))+'\n');print('YES',g,Counter(V[1:]),flush=True);return 'YES'
if __name__=='__main__':
 k,m,lo,hi,weight,sec,seed=map(int,sys.argv[1:8]);L,A=make(weight);V=[int(l.split()[0])for l in Path(sys.argv[8]).read_text().splitlines()if lo<=int(l.split()[1])<=hi];rng=np.random.default_rng(seed);rng.shuffle(V)
 for i,g in enumerate(V):
  z=go(g,k,m,L,A,sec,rng);print(i,g,z,flush=True)
  if z=='YES':break

~~~~~~


<a id="item-16042e6f8b6e"></a>

### astra_max_plane/seven_flex_period_peel.py

~~~~~~py
import sys,itertools,json,random,warnings
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples';C={}
def load(f,rot):
 D=json.loads(f.read_text())
 T={}
 for z in D['planes']:
  a=z['normal']; aa=(*a,2-sum(a)); new=tuple(aa[p]for p in rot[:7]); T[new]=z.get('mult',z.get('multiplicity'))
 return T
def peel(js,tm,trial):
 j=sum(js);P={0:R/'first_period_n7_k140.json',1:R/'tight_cyclic_7_393_g0.json',**{i:min(R.glob('seven_round_j%03d_k*.json'%i))for i in js if i>=2}};I=list(range(8));N=Counter(load(P[js[0]],I));rng=random.Random(23*trial)
 for i in js[1:]:
  if trial:rng.shuffle(I)
  N.update(load(P[i],I))
 k=sum(json.loads(P[t].read_text())['k'] for t in js)-140;m=(363*k+j)//140;f=R/('seven_round_j%03d_k%04d.json'%(j,k))
 if f.exists():return
 norms=sorted(N);nums=np.array([N[a]for a in norms]);X=np.array([[(s>>i)&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(norms).T==1).astype('int64');b=np.ones(127,dtype='int64')*140
 P=np.vstack([A,np.ones((1,len(N)),dtype='int64')]);lo=np.array([0]*127+[363]);up=np.append(A@nums-k,363)
 res=milp(np.asarray(rng.choices(range(13),k=len(N)),dtype=float),integrality=np.ones(len(N)),bounds=Bounds(0,nums),constraints=LinearConstraint(P,lo,up),options={'time_limit':tm,'mip_rel_gap':1,'threads':1})
 if res.x is None:print('no',j,k,trial,len(N),flush=True);return
 z=nums-np.rint(res.x).astype('int64');assert min(z)>=0 and sum(z)==m and min(A@z)>=k
 f.write_text(json.dumps(dict(n=7,k=k,m=m,j=j,group='flex_period_peel',planes=[dict(normal=a,mult=int(t))for a,t in zip(norms,z)if t]),separators=(',',':'))+'\n');print('OK',j,k,js,flush=True)
if __name__=='__main__':
 for l in range(6):
  for s in sys.argv[1:]:peel([int(t)for t in s.split(':')],5,l)

~~~~~~


<a id="item-ed75a6029598"></a>

### astra_max_plane/seven_focus_many.py

~~~~~~py
from seven_round_search_many import go
import sys
for j in map(int,sys.argv[3:]):
 go(sys.argv[1],j,j,532,int(sys.argv[2]))

~~~~~~


<a id="item-c60e37cb3eaf"></a>

### astra_max_plane/seven_graph_fiber_general.cpp

~~~~~~cpp
// For graphs prescribed as cuts, test residual with any real affine planes, without assuming catalog, integrality or distinctness.
#define main native_repair_unused
#include "native_missing_repair.cpp"
#undef main
int main(int ac,char**av){int low=atoi(av[1]),high=atoi(av[2]);limit=atoi(av[3]);int first=atoi(av[4]),stride=atoi(av[5]);int k=atoi(av[7]),m=atoi(av[8]);for(int j=1;j<127;j++)for(int l=1;l<127;l++)if(j*l%127==1){invp[j]=l;break;}int g,p,tri,id=-1;while(cin>>g>>p>>tri){id++;if(id%stride!=first||p<low||p>high)continue;vector<ZZ>fixed;int j=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++,j++)if(g>>j&1){ZZ z{};z[0]=1;z[a+1]=z[b+1]=1;fixed.push_back(z);}assert(fixed.size()==p);t=m-p;for(int s=1;s<128;s++){int a=0;for(auto&z:fixed)a+=hit(z,s);reqs[s]=max(0,k-a);}S.assign(1,H{});ids.clear();ids[S[0].yes]=0;mem.clear();ans.clear();ncalls=0;capped=false;bool ok=rec(vector<int>(t,0));cout<<id<<' '<<g<<' '<<p<<' '<<tri<<' '<<(ok?"yes":(capped?"hold":"no"))<<' '<<ncalls<<' '<<S.size()<<endl;if(ok){for(int j:ans)fixed.push_back(get(j));for(int s=1;s<128;s++){int q=0;for(auto &z:fixed)q+=hit(z,s);assert(q>=k);}ofstream f(av[6]);for(auto&v:fixed){for(int z:v)f<<z<<" ";f<<"\n";}return 0;}}}

~~~~~~


<a id="item-b5103a088f2f"></a>

### astra_max_plane/seven_graph_joint_price.py

~~~~~~py
"""Exact pricing accepts only integer replays; decimals are proposals. A cutoff-incomplete graph cannot be globally excluded.
Read a catalog of all augmented max rows above harmonic threshold (and cut wedge), index bitsets via native C++ helper."""
import os,sys,subprocess,numpy as np,json,warnings
from pathlib import Path
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from collections import Counter
from itertools import combinations
import ctypes
LIB=ctypes.CDLL('/tmp/s7price.so');lib=LIB.seven_price;lib.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3;lib.restype=None
TABS=np.unpackbits(np.arange(256,dtype=np.uint8).reshape(-1,1),axis=1,bitorder='little').astype('int32').T
def rowvals(A,foo):
 y=np.r_[0,foo].astype('int32').reshape(16,8);tab=np.ascontiguousarray(y@TABS,dtype='int32');out=np.empty(len(A),dtype='int32');assert sum(map(abs,foo))<2**30;lib(len(A),A.ctypes.data,tab.ctypes.data,out.ctypes.data);return out
def unpack(A):return np.unpackbits(A,axis=1,bitorder='little')[:,1:]
P=Path(__file__).parent;warnings.filterwarnings('ignore');edges=list(combinations(range(8),2));masks=range(1,128);cut=np.array([[((s>>i)^(s>>j))&1 for i,j in edges]for s in masks],dtype=np.int8);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28
class Price:
 def __init__(self,path,mw):
  self.mw=mw;self.sub=subprocess.Popen(['/tmp/s7price','query',path,str(mw)],stdin=-1,stdout=-1,text=True);self.C=np.memmap(path,dtype=dt,mode='r');self.count=0
 def load(self,g,k,m):
  self.sub.stdin.write(f'{g} {k} {m}\n');self.sub.stdin.flush();v=self.sub.stdout.readline();lb,n,all=map(int,v.split());js=np.fromstring(self.sub.stdout.readline(),dtype=np.int64,sep=' ');assert len(js)==n;C=self.C[js];A=np.ascontiguousarray(C['h']).view(np.uint8).reshape(n,16);return bool(all),C,A
 def solve(self,g,k,m,sec,num,rng,saved):
  complete,C,A0=self.load(g,k,m);ec=[i for i in range(28)if g>>i&1];t=m-len(ec);d0=np.maximum(0,k-cut[:,ec].sum(axis=1));idx=np.flatnonzero(d0);d=d0[idx];A=A0;nc=len(C);ids=np.arange(nc);proof=[];lpval=0.;hist=[]
  if nc==0:return complete,'empty',[]
  for run in range(num):
   n=len(A);unc=np.array(d>=1);target=d.astype(float)if not run else d+rng.normal(0, [.05,.1,.2,.6,.3,.1][(run-1)%6],size=len(d));target=np.maximum(.01,target)
   J=rng.choice(n,min(n,450),replace=False);y=None
   for it in range(45):
    z=linprog(-target,A_ub=unpack(A[J])[:,idx],b_ub=np.ones(len(J)),bounds=(0,1.),options=dict(threads=1,presolve=True));
    if not z.success:break
    y=z.x;yy=np.zeros(127,dtype=np.int32);yy[idx]=np.rint(y*1000000).astype('int32');val=rowvals(A,yy).astype(float)/1000000;M=val.max();
    if M<=1.0000001:break
    K=np.argpartition(-val,min(n-1,48))[:min(48,n)];K=K[val[K]>1.00000001];J0=np.union1d(J,K)
    if len(J0)==len(J):break
    J=J0
   if y is None:continue
   # Native pointwise integer multiply, optionally cross-check int64 bounds.
   w=np.rint(y*10**6).astype(np.int64);w0=np.zeros(127,dtype='int32');w0[idx]=w;score=rowvals(A,w0);Q=int(score.max());S=int(d@w);assert Q>0 and S<2**64-1
   wfull=np.zeros(127,dtype=int);wfull[idx]=w;proof.append(wfull.tolist());lpval=max(lpval,S/Q)
   if S>t*Q:
    saved[g]=dict(cut=g,k=k,m=m,complete=complete,rows=proof,counts=hist);return complete,'intduAL', [nc,len(A),lpval]
   keep=np.flatnonzero(score>=S-(t-1)*Q);hist.append(len(keep));ids=ids[keep];A=A[keep];
  n=len(A)
  if os.environ.get('SEVEN_PACK') and n<20000:
   f=Path(os.environ['SEVEN_PACK']);f.mkdir(parents=True,exist_ok=True);np.savez_compressed(f/f'g{g}.npz',remainder=t,req=d0,v=C[ids]['v'],bits=A,weights=np.array(proof,dtype=np.int32),complete=complete)
  if n>2500 or sec==0:return complete,'open',[nc,n,lpval]
  A=unpack(A)[:,idx];Z=np.vstack([A.T,np.ones(n)]);lo=[*d,t];hi=[np.inf]*len(d)+[t];z=milp(rng.random(n)*.01,integrality=np.ones(n),bounds=Bounds(0,t),constraints=LinearConstraint(Z,lo,hi),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.,random_seed=g%99991))
  if z.x is None:return complete,'milp'+str(z.status),[nc,n,lpval]
  x=np.rint(z.x).astype(int);assert np.all(A.T@x>=d)and x.sum()==t;out=[dict(den=1,mult=1,normal=[int(i in edges[j])for i in range(7)])for j in ec]
  for j in np.flatnonzero(x):
   v=list(map(int,C[ids[j]]['v']));out.append(dict(den=v[0],mult=int(x[j]),normal=v[1:8]));assert sum(v[1:])==2*v[0]
  QQ=[sum(r['mult']for r in out if sum(v for i,v in enumerate(r['normal'])if s>>i&1)==r['den'])for s in range(128)];assert QQ[0]==0 and min(QQ[1:])>=k;I=dict(n=7,k=k,m=m,g=g,planes=out);(P/'certificate_examples'/f'small7_k{k}_m{m}_jointprice.json').write_text(json.dumps(I,separators=(',',':'))+'\n');print('YES',g,Counter(QQ[1:]),flush=True);return complete,'YES',[nc,n,lpval]
if __name__=='__main__':
 k,m,lo,hi,mw,sec,num,seed=map(int,sys.argv[1:9]);fn=sys.argv[9];gs=[int(s.split()[0])for s in Path(fn).read_text().splitlines()if lo<=int(s.split()[1])<=hi];PZ=Price('/tmp/s7cost'+str(mw)+'.bin',mw);rng=np.random.default_rng(seed);rng.shuffle(gs);saved={};out=Path(sys.argv[10])
 for g in gs:
  ok,st,z=PZ.solve(g,k,m,sec,num,rng,saved);print(g,g.bit_count(),('all'if ok else 'partial'),st,z,flush=True)
  if g in saved:out.write_text(json.dumps(saved,separators=(',',':'))+'\n')
  if st=='YES':break

~~~~~~


<a id="item-f732969e0d52"></a>

### astra_max_plane/seven_graph_real_fiber.cpp

~~~~~~cpp
// For graphs prescribed as cuts, test residual with any real affine planes, without assuming catalog, integrality or distinctness.
#define main native_repair_unused
#include "native_missing_repair.cpp"
#undef main
int main(int ac,char**av){int low=atoi(av[1]),high=atoi(av[2]);limit=atoi(av[3]);int first=atoi(av[4]),stride=atoi(av[5]);int k=6,m=17;for(int j=1;j<127;j++)for(int l=1;l<127;l++)if(j*l%127==1){invp[j]=l;break;}int g,p,tri,id=-1;while(cin>>g>>p>>tri){id++;if(id%stride!=first||p<low||p>high)continue;vector<ZZ>fixed;int j=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++,j++)if(g>>j&1){ZZ z{};z[0]=1;z[a+1]=z[b+1]=1;fixed.push_back(z);}assert(fixed.size()==p);t=m-p;for(int s=1;s<128;s++){int a=0;for(auto&z:fixed)a+=hit(z,s);reqs[s]=max(0,k-a);}S.assign(1,H{});ids.clear();ids[S[0].yes]=0;mem.clear();ans.clear();ncalls=0;capped=false;bool ok=rec(vector<int>(t,0));cout<<id<<' '<<g<<' '<<p<<' '<<tri<<' '<<(ok?"yes":(capped?"hold":"no"))<<' '<<ncalls<<' '<<S.size()<<endl;if(ok){for(int j:ans)fixed.push_back(get(j));for(int s=1;s<128;s++){int q=0;for(auto &z:fixed)q+=hit(z,s);assert(q>=6);}ofstream f(av[6]);for(auto&v:fixed){for(int z:v)f<<z<<" ";f<<"\n";}return 0;}}}

~~~~~~


<a id="item-699e9b50fca0"></a>

### astra_max_plane/seven_group_refit.py

~~~~~~py
"""Exact-if-found reconstruction by reassigning two or three augmented labels of EVERY plane.
Fixed diagonal (these labels not separated) stays covered; no conclusions from solver infeasibility."""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import json,sys,warnings,random
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
P=Path(__file__).parent
def tryit(Z,U,k=6,sec=2):
 j=len(U);T=tuple(i for i in range(8)if i not in U);Z0=Counter((tuple(a[i]for i in T),sum(a[i]for i in U))for a in Z);R=[];par=[]
 for it,((outside,g),ct)in enumerate(Z0.items()):
  y=np.array([1-sum(w for i,w in enumerate(outside)if s>>i&1)for s in range(1<<len(T))],dtype='int32');pp=tuple(sorted(set(y)));V=set()
  for miss in range(j):
   for z in product(pp,repeat=j-1):V.add(z[:miss]+(g-sum(z),)+z[miss:])
  st=set()
  for z in V:
   x=[0]*8
   for i,v in zip(U,z):x[i]=int(v)
   for i,v in zip(T,outside):x[i]=int(v)
   # 2 labels = one orientation, 3 labels = all 3 singleton orientations.
   h=np.concatenate([y==b for b in z[:(1 if j==2 else 3)]])
   kk=h.tobytes()
   if kk in st:continue
   st.add(kk);R.append((tuple(x),h,ct));par.append(it)
 E=np.array([h for x,h,ct in R],dtype=int).T;B=np.vstack([np.array(par)==i for i in range(len(Z0))]).astype(int);A=np.concatenate([E,B]);q=list(Z0.values());lo=[k]*len(E)+q;hi=[np.inf]*len(E)+q
 r=milp(np.zeros(len(R)),integrality=np.ones(len(R)),bounds=Bounds(0,[c for x,h,c in R]),constraints=LinearConstraint(A,lo,hi),options=dict(time_limit=sec,mip_rel_gap=1.,threads=1))
 if r.x is None:return
 u=np.rint(r.x).astype(int);V=Counter({x:int(v)for (x,h,c),v in zip(R,u)if v});T=[sum(c for a,c in V.items()if sum(a[j]for j in range(7)if s>>j&1)==1)for s in range(128)]
 if T[0]!=0 or min(T[1:])<k or sum(V.values())!=len(Z):return
 m=len(Z);D=dict(n=7,k=k,m=m,planes=[dict(den=1,normal=a[:7],mult=c)for a,c in V.items()]);(P/'certificate_examples'/('small7_k%d_m%d_refit.json'%(k,m))).write_text(json.dumps(D,separators=(',',':'))+'\n');print('YES',k,m,U,sorted(Counter(T[1:]).items()),flush=True);return True
def main(f,j,k,seed):
 z=Path(f).read_text().splitlines();Z=[tuple(map(int,h.split()[1:]))for h in z[1:]];assert all(sum(a)==2 for a in Z)
 D=[s for s in range(1,128)if sum(sum(a[i]for i in range(7)if s>>i&1)==1 for a in Z)<k];O=[u for u in combinations(range(8),j)if all(0<sum((s>>i)&1 for i in u)<j for s in D)];random.Random(seed).shuffle(O)
 for ix,U in enumerate(O):
  if tryit(Z,U,k,3 if j==3 else 1):return
 print('none',f,j,len(O),flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))

~~~~~~


<a id="item-c6aaf391922b"></a>

### astra_max_plane/seven_interval_lp.py

~~~~~~py
"""Exact integer-interval pruning of priced native cube covers. LP is a dual-proposal oracle only: each admitted bound is recomputed with integer column knapsack. No solver infeasibility/timeout is accepted."""
import numpy as np,sys,time,json,warnings,os
from pathlib import Path
from scipy.optimize import linprog
warnings.filterwarnings('ignore');P=Path(__file__).parent
class Engine:
 def __init__(self,f,lim,sec,seed):
  with open(f)as F:
   self.t,self.r,n=map(int,F.readline().split());self.lo=np.fromstring(F.readline(),dtype=int,sep=' ');self.hi=np.fromstring(F.readline(),dtype=int,sep=' ');ls=[l.split()for l in F]
  self.X=np.array([[int(v) for v in l[2]]for l in ls]).T;self.U=np.array([int(l[0])for l in ls]);self.ids=np.array([int(l[1])for l in ls]);self.rng=np.random.default_rng(seed);self.ns=0;self.c0=0;self.elim=0;self.t0=time.perf_counter();self.lim=lim;self.sec=sec;self.best=0;self.list=[];self.fn=Path(f);self.unknown=0
 def solve(self):
  j=np.arange(len(self.U));return self.dfs(j,self.U,self.lo,self.hi,self.t,[],True,0)
 def dfs(self,J,U,L,H,t,sol,strong,depth):
  self.ns+=1;n=len(J);X=self.X[:,J];
  if self.ns>self.lim or time.perf_counter()-self.t0>self.sec:self.unknown+=1;return None
  if t<0 or U.sum()<t or np.any(H<0)or np.any(L>t):return False
  if not t:return sol if np.all(L<=0)else False
  # Original lower may be negative after a forced positive; upper capped at available count, columns clipped by individual rows.
  L=np.maximum(0,L);H=np.minimum(t,H);U=np.minimum(U,t);U=np.minimum(U,np.where(X!=0,H[:,None],t-L[:,None]).min(axis=0));
  if np.any(U<=0):return self.dfs(J[U>0],U[U>0],L,H,t,sol,strong,depth)
  if np.any(X@U<L)or np.any(U.sum()-X@U<t-H):return False
  if n==1:
   return sol+[int(J[0])]*t if t<=U[0]and np.all(t*X[:,0]>=L)and np.all(t*X[:,0]<=H)else False
  up=np.flatnonzero(H<t);dn=np.flatnonzero(L>0);B=np.vstack([X[up],-X[dn]]);b=np.r_[H[up],-L[dn]];Bf=np.ascontiguousarray(B,dtype=float);z=np.zeros(n,dtype=int);opts=dict(threads=1,presolve=True);bounds=np.c_[z,U];total=np.ones((1,n));osc=False
  side=lambda val:np.where(val>0,1,0)
  def valid(c,h,sign=1):
   for scale in (10000,1000000,100000000):
    y=np.maximum(0,np.rint(h*scale)).astype(np.int64);r=scale*c-y@B;order=np.argsort(-r);uu=U[order];s=np.cumsum(uu);k=np.searchsorted(s,t);v=(r[order[:k]]@uu[:k] if k else 0)+r[order[k]]*(t-(s[k-1]if k else 0));bound=int((y@b+v)//scale)
    if bound<sign:return bound
   return None
  Z=linprog(np.r_[np.zeros(n),1.],A_ub=np.c_[Bf,-np.ones(len(B))],b_ub=b,A_eq=np.c_[total,0.],b_eq=[t],bounds=np.vstack([bounds,[0,np.inf]]),options=opts)
  if not Z.success:return None
  if Z.fun>1e-7:
   if valid(z,-Z.ineqlin.marginals,0)is not None:self.c0+=1;return False
  base=Z.x[:n];rng=self.rng
  def objective(c):return linprog(-c,A_ub=Bf,b_ub=b,A_eq=total,b_eq=[t],bounds=bounds,options=opts)
  # Prioritize variables whose best possible value falls below the next integer; exact certificate must witness that before deletion.
  if strong:
   perm=list(np.flatnonzero(base<.999));rng.shuffle(perm);work=perm if depth==0 else perm[:min(24,len(perm))];changed=0;U1=U.copy()
   for i in work:
    c=z.copy();c[i]=1;r=objective(c)
    if not r.success:continue
    a=int(np.floor(-r.fun+1e-6))
    if a<U[i]:
     ub=valid(c,-r.ineqlin.marginals,a+1)
     if ub is not None:U1[i]=min(U1[i],ub);changed+=1;self.elim+=int(ub==0)
    if time.perf_counter()-self.t0>self.sec:break
   if changed:
    if depth==0:print('root refine',n,changed,int(sum(U1>0)),self.fn.name,flush=True)
    if np.any(U1<0):return False
    return self.dfs(J[U1>0],U1[U1>0],L,H,t,sol,depth==0 or changed>=3,depth)
  # Find an alternative feasible point chosen for a fractional branch; rounded success always checked against every row.
  if Z.fun>1e-6:
   return None
  x=base;q=np.rint(x).astype(int)
  if q.sum()==t and min(q)>=0 and np.all(q<=U)and np.all(X@q>=L)and np.all(X@q<=H):return sol+[int(i)for i,v in zip(J,q)for _ in range(v)]
  if np.max(np.abs(x-q))<1e-7:return None
  fr=x%1;score=np.minimum(fr,1-fr)+.001*rng.random(n);i=int(np.argmax(score));bound=int(np.floor(x[i]));get=np.arange(n)!=i;unknown=False
  # Integer split into case x_i >= floor(x*)+1 and x_i <= floor(x*), exhaustive; update residual exactly.
  branches=(1,0)if x[i]-bound>=.5 else(0,1)
  for k in branches:
   if k:
    l=bound+1;uu=U.copy();uu[i]-=l;I=uu>0;res=self.dfs(J[I],uu[I],L-l*X[:,i],H-l*X[:,i],t-l,sol+[int(J[i])]*l,depth<1,depth+1)
   else:
    uu=U.copy();uu[i]=bound;I=uu>0;res=self.dfs(J[I],uu[I],L,H,t,sol,depth<1,depth+1)
   if isinstance(res,list):return res
   if res is None:unknown=True
  return None if unknown else False
if __name__=='__main__':
 for f in sys.argv[4:]:
  E=Engine(f,int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]));ans=E.solve();print('result',f,'YES'if isinstance(ans,list)else('verified NO'if ans is False else 'OPEN'),E.ns,E.c0,E.elim,'wall',round(time.perf_counter()-E.t0,2),[int(E.ids[v])for v in ans]if isinstance(ans,list)else '',flush=True)

~~~~~~


<a id="item-40d048b833ee"></a>

### astra_max_plane/seven_lift_seven_templates.py

~~~~~~py
"""Constructive search: mutate a true (6,7,18) cover within the 462 true unit rows and seek 19-sheet (7,7) via a marked cut. This does not provide a negative certificate."""
import numpy as np,json,sys,random
from itertools import permutations
from collections import Counter,deque
from pathlib import Path
from seven_split_lift import run,load,P,D
x=np.array([[(s>>i)&1 for i in range(7)]for s in range(1,64)]);L=set();a=[0]*7
def comp(s,k,p=()):
 if k==1:yield p+(s,);return
 for j in range(s+1):yield from comp(s-j,k-1,p+(j,))
L=list(tuple(1-z for z in b)for b in comp(5,7));X=(x@np.array(L).T==1).T;start=tuple(sorted(L.index(a)for a,m in load(D/'upper-7-18-affine.json').items()for j in range(m)));Q=deque([start]);seen={start};rr=random.Random(71719);sols=[];score=Counter();profiles=set();B=np.array([[(s>>j)&1 for j in range(6)]for s in range(64)])
for u in range(2500):
 if not Q:break
 t=Q.popleft();h=X[list(t)].sum(axis=0);assert min(h)>=7;cand=[]
 for a in set(t):
  h0=h-X[a];bad=h0<7;Z=np.flatnonzero(np.all(X[:,bad],axis=1));ct=list(t);ct.remove(a)
  for b in Z:
   new=tuple(sorted(ct+[int(b)]))
   if new not in seen:seen.add(new);cand.append(new)
 rr.shuffle(cand);Q.extend(cand)
 v=[L[i]for i in t]
 for j in range(7):
  vals=B@np.array([a[:j]+a[j+1:]for a in v]).T;w=sum(max(Counter(v).values())for v in vals.T);fp=(w,tuple(sorted(tuple(sorted(Counter(v).values()))for v in vals.T)));score[w]+=1
  if w<384 or fp in profiles:continue
  profiles.add(fp);sols.append((w,t,j))
print('explored',u,len(seen),'scores',score,'valid scalar classes',len(profiles),flush=True);sols.sort(reverse=True)
for i,(w,t,j)in enumerate(sols):
 C=Counter(L[a]for a in t);q=run(C,j,7,1,1.)
 if i%30==0:print('lift',i,w,flush=True)
 if q:
  Y,h=q;out=dict(n=7,k=7,m=19,source='six-unit-variant',split=j,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v]);(P/'certificate_examples'/'small7_k7_m19_lift_variant.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',w,h,flush=True);break

~~~~~~


<a id="item-21eac2a1136c"></a>

### astra_max_plane/seven_low_cuts.py

~~~~~~py
"""Complete candidates for the few-cut branch: a fixed four-layer point weighting, with optimal profile 8820 for every noncut row incl wedge. Starting budget is 917 or 3857. Fully native small pack."""
from pathlib import Path
import sys,numpy as np
from itertools import permutations,combinations
from seven_graph_joint_price import TABS,rowvals,unpack,cut
from scipy.optimize import linprog
from collections import Counter
P=Path(__file__).parent;N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int8);ly=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);ww=np.array([660,5,184,243])[ly];E=list(combinations(range(8),2))
def go(g,path):
 ec=[j for j in range(28)if g>>j&1];p=len(ec);t=19-p;r=np.maximum(0,7-cut[:,ec].sum(axis=1));lb=r@ww-(t-1)*8820;S=[];cnt=0
 for d,a in [(v[0],v[1:9])for v in (list(map(int,l.split()))for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:])]+[(2,[0]*5+[1,1,2])]:
  if a==[0]*6+[1,1]:continue
  cost=int((N@a==d)@ww);assert cost<=8820
  if cost>=lb:S.extend((d,*b)for b in set(permutations(a)))
 V=np.array(S,dtype=np.int16);X=(N@V[:,1:].T==V[:,0]).T;X=np.ascontiguousarray(X);print('start',g,p,t,lb,len(S),flush=True)
 weights=[ww];Q=np.max(X@ww);S=int(r@ww);K=np.flatnonzero(X@ww>=S-(t-1)*Q);V=V[K];X=X[K];rng=np.random.default_rng(g)
 for a in range(28):
  n=len(X);d=np.maximum(.01,r+rng.normal(0,[0,.1,.2,.4][a%4],127));F=np.empty((0,127));J=rng.choice(n,min(n,400),replace=False)
  for _ in range(80):
   z=linprog(-d,A_ub=X[J],b_ub=np.ones(len(J)),bounds=(0,1),options=dict(threads=1));y=z.x;v=X@y
   if v.max()<=1.0000001:break
   K=np.argpartition(-v,min(n-1,72))[:min(72,n)];J=np.union1d(J,K)
  w=np.rint(y*10**6).astype(int);v=X@w;Q=v.max();S=int(r@w);weights.append(w)
  if S>t*Q:print('dualNO',g,a,len(X),S-t*Q,flush=True);return
  K=np.flatnonzero(v>=S-(t-1)*Q);V=V[K];X=X[K]
 print('pack',g,len(X),flush=True);xx=np.packbits(np.c_[np.zeros(len(X),dtype=X.dtype),X],axis=1,bitorder='little');path.mkdir(parents=True,exist_ok=True);np.savez_compressed(path/f'g{g}.npz',remainder=t,req=r,v=V,bits=xx,weights=np.array(weights),complete=True)
if __name__=='__main__':
 for g,p,t in np.loadtxt(sys.argv[1],dtype=int,ndmin=2):
  if p in [1,2]:go(int(g),Path(sys.argv[2]))

~~~~~~


<a id="item-a5ce5a9f58f1"></a>

### astra_max_plane/seven_low_singleton.cpp

~~~~~~cpp
// Necessary test for ANY hidden row whose true harmonic weight < cutoff in a (7,19) multicover. All its other rows must be unit.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using LL=long long;
int main(int ac,char**av){ifstream all(av[1]);string l;getline(all,l);int cut=atoi(av[2]),g=atoi(av[3]),p=__builtin_popcount((unsigned)g),rho[128]{},layer[128]{},wt[]{720,120,48,36},ws=0;
for(int s=1;s<128;s++){int a=__builtin_popcount((unsigned)s);layer[s]=min(a,8-a)-1;int jj=0,q=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,jj++)if(g>>jj&1)q+=(s>>i^s>>j)&1;rho[s]=max(0,7-q);ws+=rho[s]*wt[layer[s]];}int lb=ws-(18-p)*5040;assert(cut<=1596);
ifstream pd(av[4]);using Y=array<LL,128>;vector<Y>P,cap;vector<vector<LL>>tot;vector<array<array<LL,57>,4>>prefix;vector<LL>targets;while(getline(pd,l)){istringstream f(l);Y y{};LL tt,src=0;f>>tt;for(int s=1;s<128;s++){f>>y[s];src+=y[s]*rho[s];}P.push_back(y);targets.push_back(tt);
array<vector<LL>,4>layers;for(int s=1;s<128;s++)layers[layer[s]].push_back(y[s]);array<array<LL,57>,4>V{};for(int j=0;j<4;j++){sort(layers[j].begin(),layers[j].end(),greater<LL>());for(int i=0;i<(int)layers[j].size();i++)V[j][i+1]=V[j][i]+layers[j][i];}prefix.push_back(V);}
assert(!P.empty());vector<array<LL,4096>> table(P.size());for(int k=0;k<P.size();k++)for(int j=0;j<16;j++)for(int b=1;b<256;b++)table[k][j*256+b]=table[k][j*256+(b&(b-1))]+P[k][8*j+__builtin_ctz((unsigned)b)];
// Check every input right hand side against all unit noncut rows, not a linprog status. Wedge unlabelled row appended below.
vector<pair<array<int,9>,int>>orbs;vector<LL>m(P.size());auto eval=[&](array<U,2>const&b,int k){LL z=0;const unsigned char*c=(const unsigned char*)b.data();for(int j=0;j<16;j++)z+=table[k][j*256+c[j]];return z;};auto mask=[&](array<int,9>const&a){array<U,2>b{};int z[128]{};for(int s=1;s<128;s++){z[s]=z[s&(s-1)]+a[1+__builtin_ctz((unsigned)s)];if(z[s]==a[0])b[s>>6]|=U(1)<<(s%64);}return b;};
while(getline(all,l)){istringstream f(l);array<int,9>a;int sz,w;for(int&x:a)f>>x;f>>sz>>w;if(a[1]==0&&a[6]==0&&a[7]==1&&a[8]==1)continue;if(w==5040){do{auto b=mask(a);for(int k=0;k<P.size();k++)m[k]=max(m[k],eval(b,k));}while(next_permutation(a.begin()+1,a.end()));}else if(w>=lb&&w<cut)orbs.push_back({a,w});}
array<int,9>wd={2,0,0,0,0,0,1,1,2};auto ww=mask(wd);int weight=0;for(int s=1;s<128;s++)if(ww[s>>6]>>(s%64)&1)weight+=wt[layer[s]];if(weight>=lb&&weight<cut)orbs.push_back({wd,weight});
for(int k=0;k<P.size();k++){LL v=0;for(int s=1;s<128;s++)v+=P[k][s]*rho[s];assert(v-(18-p)*m[k]==targets[k]);}
LL visited=0,rem=0;int oc=0;for(auto [a,w]:orbs){auto b=mask(a);int ts[4]{};for(int s=1;s<128;s++)if(b[s>>6]>>(s%64)&1)ts[layer[s]]++;
bool good=true;for(int k=0;k<P.size();k++){LL z=0;for(int l=0;l<4;l++)z+=prefix[k][l][ts[l]];if(z<targets[k]){good=false;break;}}if(!good)continue;oc++;
do{visited++;b=mask(a);bool ok=true;for(int k=0;k<P.size();k++)if(eval(b,k)<targets[k]){ok=false;break;}if(ok){rem++;if(rem<40000){for(int j:a)cout<<j<<' ';cout<<'\n';}}}while(next_permutation(a.begin()+1,a.end()));}
cerr<<"graph "<<g<<" harmonic-lb "<<lb<<" tail-orbits "<<orbs.size()<<" bound-orbits "<<oc<<" visited "<<visited<<" left "<<rem<<'\n';}

~~~~~~


<a id="item-ddd7438a69c8"></a>

### astra_max_plane/seven_low_singleton.py

~~~~~~py
"""For true (7,7,19) covers, if any row has harmonic weight<1596/5040, every other row has unit weight. Exact filtering of this potentially large tail using prices generated exclusively from 1688 noncut unit rows. The cutoff 1596: total deficit4284, and every nonunit maximal has deficit at least840 (wedge included)."""
from seven_fixed_unit_fiber import make,cut,edges
from pathlib import Path
import sys,numpy as np
from scipy.optimize import linprog
def main(f,path):
 L,A=make(5040);z=np.loadtxt(f,dtype=int,ndmin=2);dest=Path(path);dest.mkdir(exist_ok=True,parents=True)
 for g,p,tri in z:
  if p not in range(1,11):continue
  ed=[i for i in range(28)if int(g)>>i&1];t=19-p;d=np.maximum(0,7-cut[:,ed].sum(axis=1));rng=np.random.default_rng(g);prices=[]
  for i in range(14):
   dv=np.maximum(.01,d+(rng.normal(size=127)*[.0,.1,.3,.8][i%4])); v=linprog(-dv,A_ub=A.T,b_ub=np.ones(len(L)),bounds=(0,1),options=dict(threads=1));y=np.rint(v.x*10**6).astype('int64');M=int(np.max(y@A.astype(int)));T=int(y@d)-(t-1)*M;prices.append((T,*y.tolist()))
  np.savetxt(dest/f'g{g}.p',np.array(prices),fmt='%d')
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-9cea628424d3"></a>

### astra_max_plane/seven_ls_pool.py

~~~~~~py
from seven_small_search import per,R
from itertools import product
from collections import Counter
def main():
 f=(R/'seven_augmented_orbits.tsv').open();next(f);out=(R/'seven_ls_pool.tsv').open('w');n=0
 for l in f:
  den,s,size,w=l.rstrip().split('\t');den=int(den);a=tuple(map(int,s.split()));M=Counter({0:1})
  for z in a:M+=Counter({u+z:c for u,c in M.items()})
  if M[den]//2<32 and int(w)<5000:continue
  for v in per(a):
   vals=[0]
   for z in v[:7]:vals+=[u+z for u in vals]
   X=sum(1<<s for s,h in enumerate(vals) if h==den);print(X%(1<<64),X>>64,den,*v,file=out);n+=1
 print(n)
if __name__=='__main__':main()

~~~~~~


<a id="item-1c094e612de0"></a>

### astra_max_plane/seven_macro_search.py

~~~~~~py
"""Finite constructive search only: equivariant visible response made with nonsymmetric deleted-label positive packets."""
import itertools,json,sys,random,warnings
from pathlib import Path
from math import comb
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
warnings.filterwarnings('ignore',message='Unrecognized options')
root=Path(__file__).parent
def run(k,limit,mode=0):
 cs=[(1,2,3),(4,5,6)] if mode!=4 else [(1,2,3)]
 gs=[]
 for powers in itertools.product(*(range(len(c))for c in cs)):
  pp=list(range(8))
  for c,t in zip(cs,powers):
   for i,v in enumerate(c):pp[v]=c[(i+t)%len(c)]
  gs.append(pp)
 def pm(S,p):
  v=sum(1<<p[i]for i in range(8)if S>>i&1);return v if v<128 else v^255
 points=set(range(1,128));ps=[]
 while points:r=min(points);ps.append(r);points-={pm(r,g)for g in gs}
 ns=set(norm(7,None));orb=[]
 while ns:
  a=min(ns);O={tuple(a[v]for v in p)for p in gs};ns-=O;orb.append(dict.fromkeys(O,1))
 base=json.loads((root.parent/'astra_cube6'/'cover-20-49-cyclic.json').read_text())
 def packet(l):
  d={}
  for normal,m in base.items():
   a=tuple(1-int(x)for x in normal);a=a[:l]+(0,)+a[l:];d[a]=m
  return d
 labels=set(range(8));fm=[]
 while labels:
  l=min(labels);O={p[l]for p in gs};labels-=O;c=Counter()
  for i in O:c.update(packet(i))
  orb.append(dict(c));fm.append(l)
 Z=np.array([[sum(w*(sum(a[i]for i in range(7)if s>>i&1)==1)for a,w in O.items())for O in orb]for s in ps],dtype='int64');y=np.array([k+(s==15)for s in ps]);m=(363*k+1)//140
 for p in [2,3,5,7,11,13]:
  try:solve_mod(Z%p,y%p,p,p)
  except AssertionError:print('bad',p,k,mode,flush=True);return
 cost=[sum(O.values())for O in orb];integ=np.ones(len(orb));lb=np.zeros(len(orb));ub=np.array([m//c for c in cost])
 if mode==3:
  # reward large macro compression; arbitrary feasible result is enough.
  obj=-np.array([0]*(len(orb)-len(fm))+cost[-len(fm):],dtype='float')
 elif mode==2:obj=np.array([sum(w*sum(x<0 for x in a)for a,w in O.items())for O in orb],dtype='float')
 else:obj=np.zeros(len(orb))
 res=milp(obj,integrality=integ,bounds=Bounds(lb,ub),constraints=LinearConstraint(Z,y,y),options={'time_limit':limit,'threads':1,'mip_rel_gap':1,'random_seed':mode+91,'presolve':True});print(k,mode,len(orb),len(ps),'macro labels',fm,'status',res.status,res.x is not None,flush=True)
 if res.x is None:return
 x=np.rint(res.x).astype('int64');assert np.array_equal(Z@x,y) and min(x)>=0;C=Counter()
 for O,t in zip(orb,x):
  if t:C.update({a:int(w*t)for a,w in O.items()})
 assert sum(C.values())==m
 for s in range(1,128):assert sum(w*(sum(a[i]for i in range(7)if s>>i&1)==1)for a,w in C.items())==k+(s==15)
 z=dict(n=7,k=k,m=m,E=15,planes=[dict(normal=a[:7],mult=t)for a,t in sorted(C.items())]);(root/'certificate_examples'/('seven_singledefect_%d.json'%k)).write_text(json.dumps(z,separators=(',',':'))+'\n');print('native verified',k,m,len(C),'packets',x[-len(fm):],flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-7a7bc9b056d3"></a>

### astra_max_plane/seven_noncut_small_construct.py

~~~~~~py
"""Positive search for 18 true noncut hyperplanes covering the 7-cube sixfold. Native final verification only."""
from pathlib import Path
import numpy as np,sys,itertools,json,warnings
from collections import Counter
from scipy.optimize import Bounds,LinearConstraint,milp,linprog
from seven_round_search_many import group
P=Path(__file__).parent;warnings.filterwarnings('ignore')
def read(mins):
 C=[]
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,v,*_=l.split('\t');v=tuple(map(int,v.split()));d=int(d);z=[0]
  for y in v[:7]:z+=[x+y for x in z]
  n=z.count(d)
  if mins<=n<64:C.append((d,v))
 return C
def go(name,k,m,rmin,sec):
 G=group(name);q=set(range(1,128));I=[]
 while q:
  s=min(q);I.append(s);q-={min(u:=sum(1<<p[j]for j in range(8)if s>>j&1),255^u)for p in G}
 B=[];O=[];I0=np.array([[(s>>i)&1 for i in range(8)]for s in I],dtype=int)
 for d,v in read(rmin):
  S=set(itertools.permutations(v))
  while S:
   a=S.pop();W={tuple(a[i]for i in p)for p in G};S-=W
   if len(W)>m:continue
   W=sorted(W);x=(I0@np.array(W).T==d).sum(axis=1);B.append([*x,len(W)]);O.append((d,W))
 if not B:return
 Z=np.array(B).T;lo=np.array([k]*len(I)+[m]);hi=np.array([np.inf]*len(I)+[m]);r=milp(np.zeros(Z.shape[1]),integrality=np.ones(Z.shape[1]),bounds=Bounds(0,m//Z[-1]),constraints=LinearConstraint(Z,lo,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.));print(name,k,m,rmin,'status',r.status,'size',Z.shape,flush=True)
 if r.x is None:return
 t=np.rint(r.x).astype(int);Y=[dict(den=d,normal=a[:7],mult=int(w))for w,(d,W)in zip(t,O)if w for a in W];h={s:sum(y['mult']for y in Y if sum(x for j,x in enumerate(y['normal'])if s>>j&1)==y['den'])for s in range(128)};assert h[0]==0 and min(list(h.values())[1:])>=k and sum(o['mult']for o in Y)==m
 J=dict(n=7,k=k,m=m,group=name,planes=Y);f=P/'certificate_examples'/f'noncut7_k{k}_m{m}_{name}.json';f.write_text(json.dumps(J,separators=(',',':'))+'\n');print('YES',name,Counter(list(h.values())[1:]),flush=True);return True
if __name__=='__main__':
 for g in sys.argv[1].split(','):
  if go(g,*map(int,sys.argv[2:])):break

~~~~~~


<a id="item-9ec1ff41ed14"></a>

### astra_max_plane/seven_one_round_group.py

~~~~~~py
from seven_round_search_many import go
import sys
j,k,t=map(int,sys.argv[1:4])
for group in sys.argv[4:]:go(group,j,j,k,t)

~~~~~~


<a id="item-bd1db8ce9665"></a>

### astra_max_plane/seven_orbit_repair.py

~~~~~~py
"""Minimal true local equivariant-response packets fixing a failed global modular charge.
A failed heuristic search never contributes a negative certificate.
"""
import itertools,json,warnings,sys
import numpy as np
from pathlib import Path
from scipy.optimize import milp,LinearConstraint,Bounds
from one_excess_symmetry import norm
warnings.filterwarnings("ignore",message="Unrecognized options")
R=Path(__file__).parent/'certificate_examples'
def left(A,b,p):
 a=A.copy()%p;t=np.eye(len(b),dtype='int64');h=0
 for j in range(a.shape[1]):
  v=np.flatnonzero(a[h:,j])
  if not len(v):continue
  i=h+v[0];a[[i,h]]=a[[h,i]];t[[i,h]]=t[[h,i]];z=pow(int(a[h,j]),-1,p);a[h]=a[h]*z%p;t[h]=t[h]*z%p;f=a[:,j].copy();f[h]=0;a=(a-f[:,None]*a[h])%p;t=(t-f[:,None]*t[h])%p;h+=1
  if h==len(b):break
 return [v for v in t[h:]if int(v@b)%p]
def search(k,G,PP,ps,B,orb,obj,tags,sgn,add,g1,g2):
 path=R/('seven_macrorep_%d_%d.json'%(g1,g2));saved=json.loads(path.read_text())if path.exists()else[];cands=[]
 def append(z):
  C={tuple(v['a']):v['m']for v in z};Z=[sum(w for a,w in C.items()if sum(a[i]for i in range(7)if m>>i&1)==1)for m in ps];add(Z,('M',C),sum(C.values()),'R',sum(C.values()));return Z
 for z in saved:append(z)
 m=(363*k+1)//140; Y=np.array([k+(s==15)for s in ps]);local={}
 for size in range(3,8):
  C=norm(size-1,None);loc=np.array(C,dtype='int64')
  sets={sum(1<<j for j in v)for v in itertools.combinations(range(8),size)}
  while sets:
   V=min(sets);lab=[i for i in range(8)if V>>i&1];orbs={int(x)for x in PP[:,V]};sets-=orbs;cross=[G[next(i for i,p in enumerate(PP[:,V])if p==s)]for s in sorted(orbs)];H=[p for p in G if sum(1<<p[i]for i in lab)==V];N=1<<(size-1);rr=[]
   def toreal(s):return min(s,(2*N-1)^s)
   X=np.array([[m>>j&1 for j in range(size-1)]for m in range(1,N)]);A=(X@loc[:,:-1].T==1).astype('int64');per=np.array([[toreal(sum(1<<lab.index(p[lab[i]])for i in range(size)if s>>i&1))for s in range(1,N)]for p in H]);sec=per.min(axis=0);D=A-A[sec-1];D=D[np.any(D,axis=1)]
   Z=np.zeros((len(ps),len(C)),dtype='int64')
   for p in cross:
    yy=[toreal(sum(1<<j for j,i in enumerate(lab)if s>>p[i]&1))for s in ps]
    Z+=np.array([A[z-1] if z else np.zeros(len(C),dtype='int64')for z in yy])
   cands.append((len(orbs),len(C),V,lab,cross,D,Z,C))
 cands.sort(key=lambda a:(a[0]*a[1]**.45,a[1]))
 for prime in [2,3,5,7,11]:
  for repeat in range(10):
   zz=np.array(B,dtype='int64').T;rows=left(zz,Y,prime)
   if not rows:break
   counts=0;best=None
   # Try to repair one failed dual, then recompute because the target may change basis character.
   for lam in rows[:2]:
    for l,nc,V,lab,cross,D,Z,C in cands:
     if l>m or nc>500:continue
     a=lam@Z%prime
     if not any(a):continue
     # First ensure defect can be nonzero even subject to unrestricted local invariance over F_p.
     h=left(D.T,a,prime) if len(D) else [1]
     if not h:continue
     counts+=1;bound=m//l;rr=np.block([[D,np.zeros((len(D),1),dtype='int64')],[a[None,:],np.array([[-prime]])]])
     rh=np.array([0]*len(D)+[1]);so=milp(np.array([1.0]*nc+[0.0]),integrality=np.ones(nc+1),bounds=Bounds(0,np.array([bound]*nc+[bound*(prime-1)])),constraints=[LinearConstraint(rr,rh,rh),LinearConstraint(np.array([1]*nc+[0]),0,bound)],options={'time_limit':1.3 if nc<100 else 3,'mip_rel_gap':0.5,'threads':1,'presolve':True})
     if so.x is None:continue
     x=np.rint(so.x[:-1]).astype('int64')
     if np.any(D@x)or int(a@x)%prime!=1 or min(x)<0:continue
     cost=int(sum(x))*l
     if best is None or cost<best[0]:best=(cost,x,lab,cross,C)
     if cost<=2*l+2 or counts>=12:break
    if best is not None:break
   if best is None:print('no local modular repair',k,g1,g2,prime,len(rows),'tries',counts,flush=True);break
   cost,x,lab,cross,C=best;CC={}
   for p in cross:
    for h,c in zip(x,C):
     if h:
      a=[0]*8
      for i,j in enumerate(lab):a[p[j]]=c[i]
      a=tuple(a);CC[a]=CC.get(a,0)+int(h)
   w=[dict(a=a,m=h)for a,h in sorted(CC.items())];zb=append(w);saved.append(w);path.write_text(json.dumps(saved,separators=(',',':'))+'\n')
   print('local modular repair',k,g1,g2,prime,cost,'planes',len(w),'labeled support',lab,flush=True)

~~~~~~


<a id="item-776a75c64243"></a>

### astra_max_plane/seven_orbits.cpp

~~~~~~cpp
// n=7 via the exact maximum determinant D_6=9 certified independently by basis_crosscheck.cpp (no external database).
// In a Cramer numerator column of 1's, subtract a chosen row from all others.
// In the remaining 6 columns each difference column is globally 0/1 or 0/-1, so abs(numerator)<=D_6.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
using namespace std;using u128=__uint128_t;using ll=long long;
ofstream types;int a[7],sums[128],cw[128],fac[8],masksz[33];u128 masks[33];
map<int,ll> hist;map<int,int> orbit_hist;ll number=0;int orbs=0,top_frac=0;
int ctz(u128 v){return uint64_t(v)?__builtin_ctzll(uint64_t(v)):64+__builtin_ctzll(uint64_t(v>>64));}
bool fullrank(u128 h){int row[7][7]{};int used=0;while(h){int x=ctz(h);h&=h-1;int v[7];for(int i=0;i<7;++i)v[i]=(x>>i)&1;for(int i=0;i<7;++i)if(v[i]){if(!(used>>i&1)){used|=1<<i;copy(v,v+7,row[i]);if(used==127)return true;break;}int t=v[i],s=row[i][i];for(int j=i+1;j<7;++j)v[j]=((s*v[j]-t*row[i][j])%127+127)%127;v[i]=0;}}return false;}
void solve(){int g=0;for(int v:a)g=gcd(g,v);if(!g)return;
 fill(masks,masks+33,0);fill(masksz,masksz+33,0);
 for(int x=1;x<128;++x){int s=sums[x^(x&-x)]+a[__builtin_ctz(x)];sums[x]=s;if(s>=1&&s<=32){masks[s]|=u128(1)<<x;++masksz[s];}}
 for(int b=1;b<=32;++b){if(masksz[b]<7||gcd(g,b)>1||!fullrank(masks[b]))continue;
  int orbit=5040;for(int i=0,j=0;i<7;i=j){j=i+1;while(j<7&&a[i]==a[j])++j;orbit/=fac[j-i];}
  int w=0;for(u128 h=masks[b];h;h&=h-1)w+=cw[ctz(h)];
  if(types.is_open()){types<<b;for(int t:a)types<<" "<<t;types<<" "<<orbit<<" "<<w<<"\n";}
  ++orbs;number+=orbit;hist[w]+=orbit;orbit_hist[w]++;if(b>1)top_frac=max(top_frac,w);
  assert(w==5040||6*(5040-w)>=5040);}
}
void gen(int k,int a0){if(k==7){solve();return;}for(a[k]=a0;a[k]<=9;++a[k])gen(k+1,a[k]);}
int main(int ac,char**av){if(ac>2)return 2;if(ac==2)types.open(av[1]);fac[0]=1;for(int i=1;i<=7;i++)fac[i]=fac[i-1]*i;for(int x=1;x<128;x++){int k=__builtin_popcount(x);cw[x]=fac[k-1]*fac[7-k];}gen(0,-9);
 cerr<<"labeled="<<number<<" hyperplane_orbits="<<orbs<<" top_fractional_units="<<top_frac<<" of 5040\n";
 cout<<"weight_units,labeled,orbits\n";
 for(auto z=hist.rbegin();z!=hist.rend();++z)cout<<z->first<<","<<z->second<<","<<orbit_hist[z->first]<<'\n';
}

~~~~~~


<a id="item-5b9f20f0c327"></a>

### astra_max_plane/seven_pack_cp.cpp

~~~~~~cpp
// Exact generalized Algorithm X; cap-and-residual pruning uses both sides, repeats allowed. No heuristic NO when node bound exceeded.
#include<bits/stdc++.h>
using namespace std;int T,R,N,orig[20000];vector<vector<unsigned char>>A;long long limit,nodes;vector<int>hot,ans;bool open;struct Opt{int j,u;};
bool rec(vector<Opt> V,vector<int>lo,vector<int>hi,int t){if(++nodes>limit){open=true;return false;}if(!t){for(int r:lo)if(r>0)return false;ans=hot;return true;}for(int j=0;j<R;j++)if(hi[j]<0||lo[j]>t)return false;
 vector<int> sub(R),nsub(R);int tot=0;for(int l=0;l<(int)V.size();){auto &[x,u]=V[l];int lim=u;for(int j=0;j<R&&lim;j++)lim=min(lim,A[x][j]?hi[j]:t-lo[j]);if(lim<=0){V[l]=V.back();V.pop_back();continue;}u=lim;tot+=u;for(int j=0;j<R;j++)if(A[x][j]){sub[j]+=u;nsub[j]++;}l++;}if(tot<t)return false;int px=-1,dir=1,best=INT_MAX;for(int j=0;j<R;j++){int L=max(0,lo[j]);int r=t-hi[j];if(sub[j]<L||tot-sub[j]<r)return false;if(L>0){int score=40*(nsub[j]-L)-2*L+(hi[j]>L?6:0);if(score<best){best=score;px=j;dir=1;}}if(r>0){int score=40*(int(V.size())-nsub[j]-r)-2*r+(lo[j]<hi[j]?6:0);if(score<best){best=score;px=j;dir=0;}}}
 if(px<0){for(auto e:V){int n=min(t,e.u);for(int i=0;i<n;i++)hot.push_back(e.j);t-=n;if(!t)break;}ans=hot;return true;}vector<pair<double,int>>opts;for(int i=0;i<int(V.size());i++)if(A[V[i].j][px]==dir){double sc=0;for(int j=0;j<R;j++){if(A[V[i].j][j]&&lo[j]>0)sc+=double(lo[j])/(.1+sub[j]);else if(!A[V[i].j][j]&&t>hi[j])sc+=double(t-hi[j])/(.1+tot-sub[j]);}opts.push_back({-sc,i});}sort(opts.begin(),opts.end());
 for(auto[sc,l]:opts){int x=V[l].j,u=V[l].u;V[l].u--;auto a=lo,b=hi;for(int j=0;j<R;j++)if(A[x][j]){a[j]--;b[j]--;}hot.push_back(x);if(rec(V,a,b,t-1))return true;hot.pop_back();if(open)return false;V[l].u=0;tot-=u;if((dir?sub[px]:tot+u-sub[px])-u<(dir?lo[px]:t-hi[px]))break;if(dir)sub[px]-=u;/* when dir=0, sub[px] unchanged */}
 return false;}
int main(int ac,char**av){limit=atoll(av[1]);cin>>T>>R>>N;vector<int>lo(R),hi(R);for(int&v:lo)cin>>v;for(int&v:hi)cin>>v;A.resize(N);vector<Opt>V;for(int i=0;i<N;i++){int u;string s;cin>>u>>orig[i]>>s;assert(s.size()==R);for(char c:s)A[i].push_back(c-'0');V.push_back({i,u});}bool y=rec(V,lo,hi,T);cout<<(y?"YES":open?"OPEN":"NO")<<" nodes "<<nodes;if(y){vector<int>h(R);assert(ans.size()==T);for(int j:ans){cout<<' '<<orig[j];for(int i=0;i<R;i++)h[i]+=A[j][i];}for(int i=0;i<R;i++)assert(lo[i]<=h[i]&&h[i]<=hi[i]);}cout<<'\n';}

~~~~~~


<a id="item-6a80014921be"></a>

### astra_max_plane/seven_pack_cp_input.py

~~~~~~py
"""Rows lower/upper and individually capped multiplicities; all bounds exact from point budgets, marked restrictions, or symmetries."""
import numpy as np,sys,os
from pathlib import Path
from itertools import combinations,permutations
E=list(combinations(range(8),2))
if not os.environ.get('SEVEN_IGNORE_CHARGE'):
 from seven_pack_sat import charges
for fn in sys.argv[2:]:
 g=int(Path(fn).stem[1:]);J=np.load(fn);t=int(J['remainder']);req=J['req'];V=[tuple(map(int,v))for v in J['v']];X=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);ed=[e for i,e in enumerate(E)if g>>i&1];H=np.zeros((len(V),len(ed)),dtype=int) if os.environ.get('SEVEN_IGNORE_CHARGE') else np.array([charges(v,ed)for v in V]);y=J['weights'];cap=X@y.T;M=cap.max(axis=0);slack=t*M-req@y.T;assert min(slack)>=0
 rows=list(X.T)+list(H.T>0);lo=list(req)+[0]*len(ed);hi=list(np.minimum(t,req+np.min(np.where(y.T>0,slack//np.maximum(1,y.T),t).astype('int64'),axis=1)))+[2]*len(ed)
 # add root discrepancy occupation caps for subsets, sound integer Chebyshev.
 seen=set()
 for j,s in enumerate(slack):
  d=M[j]-cap[:,j]
  for i in range(1,t):
   w=d*(i+1)>s;key=(i,w.tobytes());
   if key not in seen and sum(w)>i:rows.append(w);lo.append(0);hi.append(i);seen.add(key)
 U=[int(min([t]+[s//z for s,z in zip(slack,M-c)if z>0]+[a for a,b in zip(hi,np.array(rows)[:,i])if b]+[t-r for r,a in zip(req,x)if not a])) if max(h)<2 else 0 for i,(c,x,h)in enumerate(zip(cap,X,H))]
 G={tuple(p)for p in permutations(range(8))if {tuple(sorted((p[a],p[b])))for a,b in ed}==set(ed)};I={v:i for i,v in enumerate(V)}
 U=[min(U[I[w]]if w in I else 0 for w in ((v[0],)+tuple(v[j+1]for j in p)for p in G))for v in V];idx=np.flatnonzero(U);rr=[j for j,row in enumerate(rows)if lo[j] or hi[j]<t];out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
 with (out/f'g{g}.dat').open('w')as f:
  print(t,len(rr),len(idx),file=f);print(*(lo[j]for j in rr),file=f);print(*(hi[j]for j in rr),file=f)
  for i in idx:print(U[i],i,''.join(str(int(rows[j][i]))for j in rr),file=f)

~~~~~~


<a id="item-f4d36f0db2b8"></a>

### astra_max_plane/seven_pack_sat.py

~~~~~~py
"""Exact finite multicover + projection charge and canonical symmetry. Finite yes answers also verified on all 127 geometric points."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
from math import gcd
from collections import Counter
import numpy as np,sys,json,subprocess,tempfile,os
P=Path(__file__).parent;E=list(combinations(range(8),2));Q={tuple(int(j)for j in x.split()[:8]):int(x.split()[-1])for x in Path(os.environ.get('SEVEN_CHARGE_PATH','/tmp/s7charge.txt')).read_text().splitlines()}
def charges(v,ed):
 d,*u=v;out=[]
 for i,j in ed:
  a=(d,)+tuple(sorted([u[i]+u[j]]+[x for s,x in enumerate(u)if s not in(i,j)]));z=gcd(*a);out.append(Q[tuple(x//z for x in a)])
 return out
class SAT:
 def __init__(self):self.n=0;self.cc=[]
 def var(self):self.n+=1;return self.n
 def cl(self,*t):self.cc.append(t)
 def thresh(self,l,n):
  if len(l)<=1:return l
  h=len(l)//2;A=self.thresh(l[:h],n);B=self.thresh(l[h:],n);V=tuple(self.var()for i in range(min(len(A)+len(B),n)))
  for i in range(len(A)+1):
   for j in range(len(B)+1):
    k=i+j
    if 0<k<=len(V):self.cl(*((-A[i-1],)if i else ()),*((-B[j-1],)if j else ()),V[k-1])
    if k<len(V):self.cl(*((A[i],)if i<len(A)else ()),*((B[j],)if j<len(B)else ()), -V[k]);
  return V
 def bounds(self,L,lo,hi):
  L=tuple(L)
  if hi<lo or len(L)<lo:self.cl();return
  if lo==len(L):
   for v in L:self.cl(v)
   return
  if hi==0:
   for v in L:self.cl(-v)
   return
  if not lo and hi>=len(L):return
  h=min(len(L),hi+1 if hi<len(L)else lo);v=self.thresh(L,h)
  if lo:self.cl(v[lo-1]);
  if hi<len(L):self.cl(-v[hi]);
 def dump(self,path):
  with open(path,'w')as f:
   print('p cnf',self.n,len(self.cc),file=f)
   for x in self.cc:print(*x,0,file=f)
def run(f,seconds,outdir):
 g=int(Path(f).stem[1:]);J=np.load(f);t=int(J['remainder']);d=J['req'];k=7;m=19;C=[tuple(map(int,v))for v in J['v']];A=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);w=J['weights'].astype(int);U=np.min(t-np.where(A==0,d,0),axis=1);caps=Counter();bits=[];budget=[]
 edge=[e for i,e in enumerate(E)if g>>i&1];Q0=np.array([charges(v,edge)for v in C]);U[np.max(Q0,axis=1)==2]=0
 vals=A@w.T;maxm=vals.max(axis=0);slack=t*maxm-(w@d);diff=maxm[None,:]-vals;assert min(slack)>=0
 for i,u in enumerate(U):
  U[i]=min([u]+[int(s//a)for s,a in zip(slack,diff[i])if a>0]);
 graph=frozenset(edge);G=[p for p in permutations(range(8))if frozenset(tuple(sorted((p[a],p[b])))for a,b in graph)==graph];Id={v:i for i,v in enumerate(C)};assert len(Id)==len(C)
 imgs=[]
 for p in G:imgs.append([Id.get((v[0],)+tuple(v[j+1]for j in p),-1)for v in C]);
 UU=U.copy();
 for im in imgs:UU=np.minimum(UU,[U[i]if i>=0 else 0 for i in im]);
 U=UU;I=sorted(np.flatnonzero(U>0),key=lambda i:(-Q0[i].sum(),-A[i]@d,int(i)));S=SAT();vs={i:[S.var()for _ in range(U[i])]for i in I}
 for x in vs.values():
  for a,b in zip(x,x[1:]):S.cl(-b,a)
 for im in imgs:
  eq=None
  for i in I:
   j=im[i];assert j in vs and len(vs[j])==len(vs[i]);
   if i==j:continue
   for a,b in zip(vs[i],vs[j]):
    e=()if eq is None else(-eq,);S.cl(*e,a,-b);z=S.var();S.cl(*e,a,b,z);S.cl(*e,-a,-b,z);eq=z
 aref=lambda zz:[a for j in zz for a in vs[j]]
 S.bounds(aref(I),t,t)
 for h,r in enumerate(d):
  hi=min([t]+[int(r)+int(slack[j]//w[j,h]) for j in range(len(w))if w[j,h]>0]);
  if r or hi<t:S.bounds(aref(i for i in I if A[i,h]),int(r),hi)
 for h,e in enumerate(edge):S.bounds(aref(i for i in I if Q0[i,h]==1),0,2)
 seen=set()
 for c,s in enumerate(slack):
  for r in range(1,t):
   zz=tuple(i for i in I if diff[i,c]*(r+1)>s);key=(r,zz)
   if key not in seen:S.bounds(aref(zz),0,r);seen.add(key)
 outdir.mkdir(exist_ok=True,parents=True);fn=outdir/f'g{g}.cnf';S.dump(fn);print('cnf',g,len(C),'symkeep',len(I),'vars',S.n,'clauses',len(S.cc),flush=True)
 z=subprocess.run([str(P.parent/'ico_mining/external/Cadical/build/cadical'),'-t',str(seconds),'-q',str(fn)],capture_output=True,text=True);st=z.returncode;print('status',g,st,z.stdout.splitlines()[:1],flush=True)
 if st==10:
  ones={int(v)for l in z.stdout.splitlines()if l.startswith('v ')for v in l[2:].split()if int(v)>0};x=[sum(v in ones for v in vs[i])for i in I];assert sum(x)==t and min(A[I].T@x-d)>=0;src=[dict(den=1,normal=[int(j in e)for j in range(7)],mult=1)for e in edge]+[dict(den=C[i][0],normal=C[i][1:8],mult=r)for i,r in zip(I,x)if r];h=[sum(y['mult']for y in src if sum(a for j,a in enumerate(y['normal'])if p>>j&1)==y['den'])for p in range(128)];assert min(h[1:])>=7 and h[0]==0;J0=dict(n=7,k=7,m=19,g=g,planes=src);(P/'certificate_examples'/'small7_k7_m19_cadical.json').write_text(json.dumps(J0,separators=(',',':'))+'\n');print('YES',Counter(h[1:]),flush=True)
 return st
if __name__=='__main__':
 for g in sys.argv[3:]:
  if run(g,int(sys.argv[1]),Path(sys.argv[2]))==10:break

~~~~~~


<a id="item-eeb787c5f4dc"></a>

### astra_max_plane/seven_packet_orbits.py

~~~~~~py
"""Integer supercolumns whose OUTPUT, but not necessarily the individual sheets, is group-invariant.
Every hit is checked again at the native real cube. Does not impose a false symmetry on optimum.
"""
import itertools,sys,json,warnings,random
from math import comb
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples'
def submask(U,t):
 for S in itertools.combinations([i for i in range(8)if U>>i&1],t):yield sum(1<<x for x in S)
def getgroup(g1,g2):
 def bperm(S,g):
  if g==1:return [S]
  if g==3 or g==4:return [S[t:]+S[:t]for t in range(len(S))]
  return list(itertools.permutations(S))
 a=list(range(4-g1%10,4));b=list(range(4,4+(g2%10)))
 if g1==0 or g2==0:raise ValueError()
 G=[]
 for u,v in itertools.product(bperm(a,g1),bperm(b,g2)):
  p=list(range(8))
  for i,j in zip(a,u):p[i]=j
  for i,j in zip(b,v):p[i]=j
  G.append(p)
 return G
def go(k,t,g1,g2,mode):
 m=(k*363+1)//140;G=getgroup(g1,g2);PP=np.array([[sum(1<<g[i]for i in range(8)if s>>i&1)for s in range(256)]for g in G],dtype='int64');ps=[];pt=set(range(1,128))
 while pt:
  r=min(pt);ps.append(r);pp=PP[:,r];pt-=set(np.minimum(pp,255^pp).tolist())
 S=set(norm(7,None));orb=[];B=[];obj=[];tags=[];sgn=[]
 def add(z,O,c,tag,penalty):
  if c<=m:
   id0=tuple(z)
   if id0 in cache:return
   cache.add(id0);orb.append(O);B.append(z);obj.append(c);tags.append(tag);sgn.append(penalty)
 cache=set()
 while S:
  a=min(S);O={tuple(a[i]for i in g)for g in G};S-=O;c=len(O)
  if c<=m:add([sum(sum(v[i]for i in range(7)if w>>i&1)==1 for v in O)for w in ps],('N',O),c,'U',sum(sum(z<0 for z in v)for v in O))
 bs=[json.loads(f.read_text()) for f in sorted(R.glob('packet[3-6]_*.json'))]
 C0=json.loads((R.parent.parent/'astra_cube6'/'cover-20-49-cyclic.json').read_text());bs+=[dict(n=6,k=20,e=0,m=49,E=0,planes=[dict(normal=[1-int(x)for x in c],mult=h)for c,h in C0.items()])]
 for P in bs:
  N=P['n']+1;s=P['E'].bit_count();e=P['e'];K=P['k'];cost=P['m']
  def canon(v,w):return (v,min(w,v^w))if s*2==N else (v,w)
  V={canon(v,w) for v in submask(255,N)for w in submask(v,s)}
  while V:
   v,w=min(V);O={canon(int(x),int(z))for x,z in zip(PP[:,v],PP[:,w])};V-=O;c=len(O)*cost
   if c>m:continue
   z=[sum(K*int((W&v)not in(0,v))+e*int((W&v)in(w,v^w))for v,w in O)for W in ps]
   add(z,('P',P,O),c,'P%d/%d:%d,%d'%(N-1,K,s,e),len(O))
 if mode>=10:
  from seven_orbit_repair import search
  search(k,G,PP,ps,B,orb,obj,tags,sgn,add,g1,g2);mode%=10
 Z=np.array(B,dtype='int64').T;Y=np.array([k+int(s==15)for s in ps],dtype='int64')
 for p in [2,3,5,7]:
  try:solve_mod(Z%p,Y%p,p,p)
  except AssertionError:print('bad lattice',k,g1,g2,p,flush=True);return
 if mode==0: o=np.zeros(len(orb))
 if mode==1:o=np.array(sgn,dtype='float')
 if mode==2:o=np.array([int(tag!='U') for tag in tags],dtype='float')
 if mode==3:o=np.array([int(tag=='U') for tag in tags],dtype='float')
 if mode==4:o=np.array([random.Random(i+123).randrange(100)/100 for i in range(len(orb))],dtype='float')
 print('start',k,g1,g2,mode,len(G),len(ps),len(orb),flush=True)
 result=milp(o,integrality=np.ones(len(o)),bounds=Bounds(0,[m//v for v in obj]),constraints=LinearConstraint(Z,Y,Y),options={'time_limit':t,'mip_rel_gap':1,'threads':1,'random_seed':29+mode,'presolve':True})
 if result.x is None:print('not found',k,g1,g2,mode,result.status,flush=True);return
 x=np.rint(result.x).astype('int64');assert not np.any(Z@x-Y);C=Counter();counts=Counter()
 for h,F,tag in zip(x,orb,tags):
  if not h:continue
  counts[tag]+=int(h)
  if F[0]=='M':
   C.update({a:int(h*w)for a,w in F[1].items()});continue
  if F[0]=='N':
   C.update({a:int(h)for a in F[1]});continue
  _,P,O=F;s=P['E'].bit_count();U=P['n']+1
  for v,w in O:
   if w.bit_count()!=s:w=v^w
   old=[i for i in range(U)if P['E']>>i&1]+[i for i in range(U)if not P['E']>>i&1]
   new=[j for j in range(8)if w>>j&1]+[j for j in range(8)if (v^w)>>j&1]
   for z in P['planes']:
    a=[0]*8
    for i,j in zip(old,new):a[j]=z['normal'][i]
    C[tuple(a)]+=int(h)*z['mult']
 assert sum(C.values())==m
 for s in range(1,128):assert sum(w for a,w in C.items()if sum(a[i]for i in range(7)if s>>i&1)==1)==k+(s==15)
 fname=R/('seven_singledefect_%d.json'%k);fname.write_text(json.dumps(dict(n=7,k=k,m=m,E=15,planes=[dict(normal=a[:7],mult=w)for a,w in sorted(C.items())]),separators=(',',':'))+'\n');print('SUCCESS',k,mode,g1,g2,m,len(C),counts,flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-e5b6670a493d"></a>

### astra_max_plane/seven_period_dominance.py

~~~~~~py
"""Minimal orbitwise completion of an actual 140-period under C3xC3; this is only a construction probe."""
import itertools,json
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from one_excess_symmetry import norm
R=Path(__file__).parent/'certificate_examples'
def search(q=6):
 D=json.loads((R/'first_period_n7_k140.json').read_text());W=Counter({tuple(z['normal'])+(2-sum(z['normal']),):z['multiplicity'] for z in D['planes']});un=list(norm(7,None));ix={c:i for i,c in enumerate(un)};ws=np.array([W[c]for c in un]);X=np.array([[s>>i&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(un).T[:7,:]==1).astype('int32');l=[]
 labels=range(8);mxl=0
 for a in itertools.combinations(labels,3):
  for b in itertools.combinations(sorted(set(labels)-set(a)),3):
   if a>b:continue
   fix=sorted(set(labels)-set(a)-set(b));G=[]
   for x,y in itertools.product(range(3),repeat=2):
    p=list(labels)
    for O,h in [(a,x),(b,y)]:
     for i,label in enumerate(O):p[label]=O[(i+h)%len(O)]
    G.append(p)
   maxes={}
   for c,t in W.items():
    O={tuple(c[i]for i in p)for p in G};v=max(W[z]for z in O)
    for z in O:maxes[ix[z]]=v
   tot=sum(maxes.values());hi=max(sum(v for z,v in maxes.items()if A[s,z])for s in range(127))
   l.append((tot,hi,a,b,fix,G,maxes))
 print('best raw completions',[(x[0],x[1],x[2],x[3])for x in sorted(l,key=lambda a:a[:2])[:8]],flush=True)
 for tot,hi,a,b,fix,G,maxes in sorted(l,key=lambda a:a[:2])[:q]:
  if hi>394 or tot>1019:continue
  low=np.array([maxes.get(i,0)for i in range(len(un))]);S=set(un);orbs=[]
  while S:
   c=min(S);O={tuple(c[i]for i in p)for p in G};S-=O;orbs.append(sorted(ix[z]for z in O))
  Z=np.stack([A[:,O].sum(axis=1)for O in orbs],axis=1);cand=np.unique(Z,axis=0,return_index=True)[1]
  for fix0 in fix:
   e=sum(1<<j for j in a+(fix0,));e=min(e,255^e);t=np.array([393+int(s==e)for s in range(1,128)])-A@low
   if min(t)<0:continue
   res=milp(np.zeros(len(orbs)),integrality=np.ones(len(orbs)),bounds=Bounds(0,200),constraints=LinearConstraint(Z[cand],t[cand],t[cand]),options={'time_limit':9,'mip_rel_gap':1,'presolve':True})
   if res.x is None:continue
   mult=low-ws
   for O,x in zip(orbs,np.rint(res.x).astype('int64')):mult[O]+=x
   y=A@mult;assert min(mult)>=0 and all(h==253+int(s==e)for s,h in enumerate(y,1))
   w=dict(n=7,k=253,m=int(sum(mult)),E=e,planes=[dict(normal=c[:7],mult=int(h))for c,h in zip(un,mult)if h]);(R/'seven_singledefect_253.json').write_text(json.dumps(w,separators=(',',':'))+'\n');print('success',tot,hi,a,b,e,flush=True);return
if __name__=='__main__':search()

~~~~~~


<a id="item-a20556500a74"></a>

### astra_max_plane/seven_period_peel.py

~~~~~~py
import sys,itertools,json,random,warnings
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples';C={}
def load(f,rot):
 D=json.loads(f.read_text())
 T={}
 for z in D['planes']:
  a=z['normal']; aa=(*a,2-sum(a)); new=tuple(aa[p]for p in rot[:7]); T[new]=z.get('mult',z.get('multiplicity'))
 return T
def peel(js,tm,trial):
 j=sum(js);P={0:R/'first_period_n7_k140.json',1:R/'tight_cyclic_7_393_g0.json',**{i:min(R.glob('seven_round_j%03d_k*.json'%i))for i in js if i>=2}};I=list(range(8));N=Counter(load(P[js[0]],I));rng=random.Random(23*trial)
 for i in js[1:]:
  if trial:rng.shuffle(I)
  N.update(load(P[i],I))
 k=sum(json.loads(P[t].read_text())['k'] for t in js)-140;m=(363*k+j)//140;f=R/('seven_round_j%03d_k%04d.json'%(j,k))
 if f.exists():return
 norms=sorted(N);nums=np.array([N[a]for a in norms]);X=np.array([[(s>>i)&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(norms).T==1).astype('int64');b=np.ones(127,dtype='int64')*140
 res=milp(np.asarray(rng.choices(range(13),k=len(N)),dtype=float),integrality=np.ones(len(N)),bounds=Bounds(0,nums),constraints=LinearConstraint(A,b,b),options={'time_limit':tm,'mip_rel_gap':1,'threads':1})
 if res.x is None:print('no',j,k,trial,len(N),flush=True);return
 z=nums-np.rint(res.x).astype('int64');assert min(z)>=0 and sum(z)==m and min(A@z)>=k
 f.write_text(json.dumps(dict(n=7,k=k,m=m,j=j,group='period_peel',planes=[dict(normal=a,mult=int(t))for a,t in zip(norms,z)if t]),separators=(',',':'))+'\n');print('OK',j,k,js,flush=True)
if __name__=='__main__':
 for l in range(6):
  for s in sys.argv[1:]:peel([int(t)for t in s.split(':')],5,l)

~~~~~~


<a id="item-3045df8126e1"></a>

### astra_max_plane/seven_priced_columns.cpp

~~~~~~cpp
// Priced true incidence column generation for a fixed cut graph. Disk binary layout: <QQ9bhx, sizes 28 >.
// Fractional discovery only uses floating point externally; initial and final pricing is integer-only.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using I=int64_t;
#pragma pack(push,1)
struct Col{U w[2];int8_t v[9];int16_t cost;uint8_t pad;};
#pragma pack(pop)
static_assert(sizeof(Col)==28);U layers[4][2]{};int wt[]{720,120,48,36};
int generate(string filename,int lo){ifstream f(filename);string l;getline(f,l);vector<pair<array<int,9>,int>>V;while(getline(f,l)){istringstream g(l);array<int,9>b;int sz,val;for(int&x:b)g>>x;g>>sz>>val;if(val>=lo&&!(b[1]==0&&b[6]==0&&b[7]==1&&b[8]==1))V.push_back({b,val});}array<int,9>e{2,0,0,0,0,0,1,1,2};V.push_back({e,-1});I n=0;for(auto [b,weight]:V){do{Col c{};for(int i=0;i<9;i++)c.v[i]=b[i];int s[128]{};for(int z=1;z<128;z++){s[z]=s[z&(z-1)]+b[1+__builtin_ctz(z)];if(s[z]==b[0])c.w[z>>6]|=U(1)<<(z%64);}for(int j=0;j<4;j++)c.cost+=wt[j]*(__builtin_popcountll(c.w[0]&layers[j][0])+__builtin_popcountll(c.w[1]&layers[j][1]));assert(weight==-1||c.cost==weight);if(c.cost>=lo){fwrite(&c,sizeof(c),1,stdout);n++;}}while(next_permutation(b.begin()+1,b.end()));}cerr<<"catalog "<<n<<" min weight "<<lo<<"\n";return 0;}
int main(int ac,char**av){for(int s=1;s<128;s++){int k=__builtin_popcount((unsigned)s);k=min(k,8-k);layers[k-1][s>>6]|=U(1)<<(s%64);}if(string(av[1])=="write")return generate(av[2],atoi(av[3]));ifstream file(av[2],ios::binary);vector<Col>C;Col c;while(file.read((char*)&c,sizeof(c)))C.push_back(c);const int minweight=atoi(av[3]);ios::sync_with_stdio(false);cin.tie(nullptr);int g,k,m;
while(cin>>g>>k>>m){int p=__builtin_popcount((unsigned)g);U pos[2]{};int den=0;for(int s=1;s<128;s++){int i0=0,h=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,i0++)if((g>>i0)&1)h+=(s>>i^s>>j)&1;int e=max(k-h,0);if(e){pos[s>>6]|=U(1)<<(s%64);int t=__builtin_popcount((unsigned)s);den+=wt[min(t,8-t)-1]*e;}}int lb=den-(m-p-1)*5040;vector<unsigned>ids;I pair=0;for(unsigned i=0;i<C.size();i++){auto &c=C[i];if(c.cost<lb)continue;int w=0;auto a=pos[0]&c.w[0],b=pos[1]&c.w[1];for(int j=0;j<4;j++)w+=wt[j]*(__builtin_popcountll(a&layers[j][0])+__builtin_popcountll(b&layers[j][1]));if(w>=lb){ids.push_back(i);pair+=w;}}cout<<lb<<' '<<ids.size()<<' '<<(lb>=minweight)<<'\n';for(int i:ids)cout<<i<<' ';cout<<endl;}
return 0;}

~~~~~~


<a id="item-f6ab9b03f251"></a>

### astra_max_plane/seven_projected_charge.cpp

~~~~~~cpp
// For all marked 7D maximal traces (+wedge), classify contractions: 2=empty; 1=can extend to a 6D nonunit extreme; 0=only unit max extensions.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using V=array<int,8>;int main(int ac,char**av){ifstream a(av[1]),b(av[2]);int den,weight;vector<U>non;unordered_map<U,int>maxplanes;V v;while(b>>den>>weight){array<int,7>s;for(auto&x:s)b>>x;do{int z[64]{};U mask=0;for(int p=1;p<64;p++){z[p]=s[__builtin_ctz(p)]+z[p&(p-1)];if(z[p]==den)mask|=1ull<<(p-1);}maxplanes[mask]=weight<60;if(weight<60)non.push_back(mask);}while(next_permutation(s.begin(),s.end()));}assert(maxplanes.size()==223559&&non.size()==223097);set<V>targets;string l;getline(a,l);vector<array<int,9>>all;while(getline(a,l)){istringstream st(l);array<int,9>r;for(int&x:r)st>>x;all.push_back(r);}all.push_back({2,0,0,0,0,0,1,1,2});for(auto r:all)for(int i=1;i<=8;i++)for(int j=1;j<i;j++){V z{r[0]};int h=1;for(int k=1;k<=8;k++)if(k!=i&&k!=j)z[h++]=r[k];z[h]=r[i]+r[j];sort(z.begin()+1,z.end());int g=0;for(int x:z)g=gcd(g,abs(x));for(int&x:z)x/=g;targets.insert(z);}unordered_map<U,int>memo;array<int,3>cnt{};for(auto z:targets){U mask=0;int q[64]{};for(int p=1;p<64;p++){q[p]=z[1+__builtin_ctz(p)]+q[p&(p-1)];if(q[p]==z[0])mask|=1ull<<(p-1);}int id;if(!mask)id=2;else if(maxplanes.count(mask))id=maxplanes[mask];else if(memo.count(mask))id=memo[mask];else{id=0;for(U h:non)if((h&mask)==mask){id=1;break;}memo[mask]=id;}cnt[id]++;for(int u:z)cout<<u<<' ';cout<<id<<'\n';}cerr<<targets.size()<<' '<<maxplanes.size()<<' '<<memo.size()<<" classes by charge "<<cnt[0]<<' '<<cnt[1]<<' '<<cnt[2]<<'\n';}

~~~~~~


<a id="item-32e95f4ce3c5"></a>

### astra_max_plane/seven_quick_extra.py

~~~~~~py
import sys,itertools,json
from seven_round_search_many import build,qs,R,group
from scipy.optimize import milp,Bounds,LinearConstraint
import numpy as np
from pathlib import Path
def go(gn,j,k,tm):
 A,ors,ps,w=build(gn);h=len(ps);m=(363*k+j)//140;assert m*140==363*k+j
 # Let native excess e>=0 be optimized by the solver, instead of going through expensive modular orbits.
 # Allow only exact harmonic budget and no specified layer choice.
 P=np.block([[A[:-1,:],-np.eye(h,dtype='int64')],[A[-1:,:],np.zeros((1,h),dtype='int64')]]);y=np.array([k]*h+[m]);ll=np.zeros(P.shape[1]);uu=np.array([m//len(O) for O in ors]+[3*j//v for v in w]);c=np.array([sum(sum(v<0 for v in a)for a in O) for O in ors]+[0]*h)
 for L in [0,1,2]:
  print('test',gn,j,k,L,flush=True)
  bounds=uu.copy()
  if L==0:
   for i,O in enumerate(ors):
    if max(a.count(0) for a in O)<2: bounds[i]=0
  elif L==1:
   for i,O in enumerate(ors):
    if min(O[0])<-2: bounds[i]=0
  sol=milp(c,integrality=np.ones(len(c)),bounds=Bounds(ll,bounds),constraints=LinearConstraint(P,y,y),options={'time_limit':tm,'mip_rel_gap':1,'threads':1,'presolve':True,'random_seed':37+j})
  if sol.x is None:continue
  x=np.rint(sol.x).astype('int64');assert np.array_equal(P@x,y)and min(x)>=0;C={v:int(b)for b,O in zip(x,ors)if b for v in O};out=dict(n=7,k=k,m=m,j=j,group=gn,planes=[dict(normal=a[:7],mult=b)for a,b in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',gn,j,k,flush=True);return
if __name__=='__main__':
 for v in sys.argv[2:]:
  j,k=map(int,v.split(':'));go(sys.argv[1],j,k,7)

~~~~~~


<a id="item-413f54fe723c"></a>

### astra_max_plane/seven_round_batch.py

~~~~~~py
"""Unrestricted values from any verified positive orbit multiset, with a bound on orbit-excess slack."""
from seven_round_search import build,R
from seven_cutoff import go as table
from scipy.optimize import milp,LinearConstraint,Bounds
import numpy as np
import sys,json,warnings,contextlib,io
warnings.filterwarnings('ignore',message='Unrecognized options')
def run(name,limit,theta,mode,seconds):
 with contextlib.redirect_stdout(io.StringIO()):tab=table()
 A,G,ps,w=build(name);w=np.array(w);n=len(w);size=A[-1];rr=sorted(range(1,140),key=lambda j:(-tab[j][0],j));todo=0
 for j in rr:
  if tab[j][0]<=theta:continue
  k0=j*113%140;ms=min([tab[j][0],limit+1]+[json.loads(f.read_text())['k']for f in R.glob('seven_round_j%03d_k*.json'%j)])
  # Start at last k below target threshold, then try smaller if first was possible.
  kk=list(range(k0,ms,140));kk.sort(key=lambda z:(z>theta,-z if z<=theta else z));qq=[k for k in kk if k>0]
  for k in qq:
   m=(363*k+j)//140;ids=np.flatnonzero(size<=m);Z=A[:,ids];mn=[k]*n+[m];mx=[k+int(3*j//p)for p in w]+[m]
   if mode==0:obj=np.zeros(len(ids))
   else:obj=np.array([sum(sum(c<0 for c in a)for a in G[z])for z in ids],dtype='float')
   x=milp(obj,integrality=np.ones(len(ids)),bounds=Bounds(0,m//size[ids]),constraints=LinearConstraint(Z,mn,mx),options={'time_limit':seconds,'threads':1,'presolve':True,'mip_rel_gap':1,'random_seed':91+mode})
   if x.x is None:continue
   z=np.rint(x.x).astype('int64');assert min(z)>=0 and min(Z[:-1]@z)>=k and Z[-1]@z==m
   C={c:int(t)for idx,t in zip(ids,z)if t for c in G[idx]}
   assert sum(C.values())==m and min(sum(h for c,h in C.items()if sum(c[i]for i in range(7)if S>>i&1)==1)for S in range(1,128))>=k
   out=dict(n=7,k=k,m=m,j=j,group=name,planes=[dict(normal=c[:7],mult=h)for c,h in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',name,j,k,m,flush=True);break
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))

~~~~~~


<a id="item-972f171400c6"></a>

### astra_max_plane/seven_round_search.py

~~~~~~py
"""Finite, positive one-period certificate accelerator for the unrestricted seven-cube.
Small orbit subfamilies are only construction devices, never lower-bound assumptions.
"""
import itertools,sys,json,warnings,random
from math import comb
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
from seven_orbit_repair import left
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples'; qs=[0,7,42,105,140,105,42,7]
def group(name):
 # Each generator is a tuple of disjoint cycles.
 a,b,c,d=[((j,j+1),)for j in range(0,8,2)]
 s=[((0,2),(1,3)),((4,6),(5,7))];rotwp=((0,2,4,6),(1,3,5,7));pair23=((2,4),(3,5));seq={
 'd8v4':[a,b,c,d,s[0]],'v16':[a,b,c,d],'w128':[a,b,c,d,*s,((0,4),(1,5),(2,6),(3,7))],'d8c4':[a,b,s[0],((4,5,6,7),)],'c4v4':[((0,1,2,3),),c,d],'v8':[a,b,c],'aff2':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7))],'aff16':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7)),((2,3),(6,7))],'d8d8':[a,b,c,d,*s], 'pair64':[a,b,c,d,rotwp], 'd8s2':[a,b,c,s[0]],'s3v8':[((0,1),),((0,1,2),),((3,4),),((5,6),)],'s3s3':[((0,1),),((0,1,2),),((3,4),),((3,4,5),)],'c3c3':[((0,1,2),),((3,4,5),)],'s3c3':[((0,1),),((0,1,2),),((3,4,5),)],'f42':[((0,1,2,3,4,5,6),),((1,3,2,6,4,5),)],'fano168':[((0,1,2,3,4,5,6),),((0,1),(2,4)),((1,2,4),(3,6,5))],'c5c3':[((0,1,2,3,4),),((5,6,7),)],'c7':[((0,1,2,3,4,5,6),)],'f21':[((0,1,2,3,4,5,6),),((1,2,4),(3,6,5))],'c5':[((0,1,2,3,4),)],'c3':[((0,1,2),)],'d14':[((0,1,2,3,4,5,6),),((1,6),(2,5),(3,4))],'c8':[((0,1,2,3,4,5,6,7),)],'c4c4':[((0,1,2,3),),((4,5,6,7),)],'s4s3':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6),)],'s4s4':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6,7),)],'s4v4':[((0,1),),((0,1,2,3),),c,d], 's3cube': [a,b,c,((0,2,4),(1,3,5)),((0,2),(1,3))]}
 gi=[]
 for cs in seq[name]:
  g=list(range(8))
  for C in cs:
   for i,j in zip(C,C[1:]+C[:1]):g[i]=j
  gi.append(g)
 G={tuple(range(8))};todo=list(G)
 while todo:
  p=todo.pop()
  for g in gi:
   h=tuple(p[i]for i in g)
   if h not in G:todo.append(h);G.add(h)
 return G
def build(name):
 G=group(name);pt=set(range(1,128));ps=[];weight=[]
 while pt:
  s=min(pt);O={min(z:=sum(1<<p[i]for i in range(8)if s>>i&1),255^z)for p in G};pt-=O;ps.append(s);weight.append(len(O)*420//qs[s.bit_count()])
 U=set(norm(7,None));orb=[]
 while U:
  c=min(U);O={tuple(c[i]for i in p)for p in G};U-=O;orb.append(sorted(O))
 A=np.array([[sum(sum(v[i]for i in range(7)if s>>i&1)==1 for v in O)for O in orb]for s in ps]+[[len(O)for O in orb]],dtype='int64')
 return A,orb,ps,weight
def go(groupname,jlo,jhi,klim,tm):
 A0,grp,ps,weights=build(groupname);h=len(weights);weights=np.array(weights);jorder=list(range(jlo,jhi+1));print('group',groupname,len(ps),len(grp),flush=True)
 for j in jorder:
  k0=113*j%140
  prior=sorted(R.glob('seven_round_j%03d_k*.json'%j));maxk=min([klim]+[json.loads(x.read_text())['k']-1 for x in prior])
  for k in range(k0 if k0 else 140,maxk+1,140):
   m=(k*363+j)//140;assert m*140-k*363==j;cols=[i for i,O in enumerate(grp)if len(O)<=m];A=A0[:,cols];ors=[grp[i]for i in cols];budget=3*j;opt=[i for i,w in enumerate(weights)if w<=budget];E=np.zeros(h,dtype='int64');V=[]
   def rec(z,r):
    if z==len(opt):
     if r==0:V.append(E.copy())
     return
    i=opt[z]
    for l in range(r//weights[i]+1):E[i]=l;rec(z+1,r-l*weights[i])
    E[i]=0
   rec(0,budget)
   # Raw integral congruence annihilator of A modulo each small prime, for all eligible targets at once.
   pos=[];test=np.ones(h+1,dtype='int64')
   for p in [2,3,5,7]:
    # left(A,b) returns only b-nonzero forms, hence get full left kill via applying to each coordinate.
    vv={tuple(v)for i in range(h+1)for v in left(A,np.eye(h+1,dtype='int64')[i],p)}
    if vv:pos.append((p,np.array(list(vv),dtype='int64')))
   poss=[]
   for e in V:
    y=np.array([k+z for z in e]+[m],dtype='int64')
    if any(np.any(L@y%p)for p,L in pos):continue
    try:
     for p,v in [(2,8),(3,9)]:solve_mod(A%v,y%v,p,v)
    except AssertionError:continue
    poss.append(y)
   rng=random.Random(1+j+k);rng.shuffle(poss);ok=False
   for y in poss[:3]:
    z=milp(np.array([sum(sum(v<0 for v in c)for c in O)for O in ors],dtype='float'),integrality=np.ones(len(ors)),bounds=Bounds(0,[m//len(O)for O in ors]),constraints=LinearConstraint(A,y,y),options={'time_limit':tm,'mip_rel_gap':1,'threads':1,'random_seed':41,'presolve':True})
    if z.x is None:continue
    x=np.rint(z.x).astype('int64');assert np.array_equal(A@x,y)and min(x)>=0
    C={c:int(b) for O,b in zip(ors,x)if b for c in O};assert sum(C.values())==m
    yall=[sum(b for c,b in C.items()if sum(c[i]for i in range(7)if s>>i&1)==1)for s in range(1,128)]
    assert min(yall)>=k;out=dict(n=7,k=k,m=m,j=j,group=groupname,planes=[dict(normal=c[:7],mult=b)for c,b in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',j,k,m,groupname,flush=True);ok=True;break
   if ok:break
if __name__=='__main__':go(sys.argv[1],*map(int,sys.argv[2:]))

~~~~~~


<a id="item-34d5199ba670"></a>

### astra_max_plane/seven_round_search_many.py

~~~~~~py
"""Finite, positive one-period certificate accelerator for the unrestricted seven-cube.
Small orbit subfamilies are only construction devices, never lower-bound assumptions.
"""
import itertools,sys,json,warnings,random
from math import comb
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
from seven_orbit_repair import left
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples'; qs=[0,7,42,105,140,105,42,7]
def group(name):
 # Each generator is a tuple of disjoint cycles.
 a,b,c,d=[((j,j+1),)for j in range(0,8,2)]
 s=[((0,2),(1,3)),((4,6),(5,7))];rotwp=((0,2,4,6),(1,3,5,7));pair23=((2,4),(3,5));seq={
 'c5c2':[((0,1,2,3,4),),((5,6),)],'c3c2':[((0,1,2),),((3,4),)],'c3c2c2':[((0,1,2),),((3,4),),((5,6),)],'c3c2diag':[((0,1,2),),((3,4),(5,6))],'c3diag':[((0,1,2),(3,4,5))],'cross24':[((0,1,2,3),(4,5)),((0,2),(4,5),(6,7))],'diag4':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7))],'c6diag':[((0,1,2,3,4,5),)],'c62':[((0,1,2,3,4,5),(6,7))],'d3diag':[((0,1,2),(3,4,5)),((1,2),(4,5))],'d8diag':[((0,1,2,3),(4,5,6,7)),((1,3),(5,7))],'c4diag':[((0,1,2,3),(4,5,6,7))],'c3diag_two':[((0,1,2),(3,4,5)),((6,7),)],'c3swap':[((0,1,2),),((3,4,5),),((0,3),(1,4),(2,5))],'d8v4':[a,b,c,d,s[0]],'v16':[a,b,c,d],'w128':[a,b,c,d,*s,((0,4),(1,5),(2,6),(3,7))],'d8c4':[a,b,s[0],((4,5,6,7),)],'c4v4':[((0,1,2,3),),c,d],'v8':[a,b,c],'aff2':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7))],'aff16':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7)),((2,3),(6,7))],'d8d8':[a,b,c,d,*s], 'pair64':[a,b,c,d,rotwp], 'd8s2':[a,b,c,s[0]],'s3v8':[((0,1),),((0,1,2),),((3,4),),((5,6),)],'s3s3':[((0,1),),((0,1,2),),((3,4),),((3,4,5),)],'c3c3':[((0,1,2),),((3,4,5),)],'s3c3':[((0,1),),((0,1,2),),((3,4,5),)],'f42':[((0,1,2,3,4,5,6),),((1,3,2,6,4,5),)],'fano168':[((0,1,2,3,4,5,6),),((0,1),(2,4)),((1,2,4),(3,6,5))],'c5c3':[((0,1,2,3,4),),((5,6,7),)],'c7':[((0,1,2,3,4,5,6),)],'f21':[((0,1,2,3,4,5,6),),((1,2,4),(3,6,5))],'c5':[((0,1,2,3,4),)],'c3':[((0,1,2),)],'d14':[((0,1,2,3,4,5,6),),((1,6),(2,5),(3,4))],'c8':[((0,1,2,3,4,5,6,7),)],'c4c4':[((0,1,2,3),),((4,5,6,7),)],'s4s3':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6),)],'s4s4':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6,7),)],'s4v4':[((0,1),),((0,1,2,3),),c,d], 's3cube': [a,b,c,((0,2,4),(1,3,5)),((0,2),(1,3))]}
 gi=[]
 for cs in seq[name]:
  g=list(range(8))
  for C in cs:
   for i,j in zip(C,C[1:]+C[:1]):g[i]=j
  gi.append(g)
 G={tuple(range(8))};todo=list(G)
 while todo:
  p=todo.pop()
  for g in gi:
   h=tuple(p[i]for i in g)
   if h not in G:todo.append(h);G.add(h)
 return G
def build(name):
 G=group(name);pt=set(range(1,128));ps=[];weight=[]
 while pt:
  s=min(pt);O={min(z:=sum(1<<p[i]for i in range(8)if s>>i&1),255^z)for p in G};pt-=O;ps.append(s);weight.append(len(O)*420//qs[s.bit_count()])
 U=set(norm(7,None));orb=[]
 while U:
  c=min(U);O={tuple(c[i]for i in p)for p in G};U-=O;orb.append(sorted(O))
 A=np.array([[sum(sum(v[i]for i in range(7)if s>>i&1)==1 for v in O)for O in orb]for s in ps]+[[len(O)for O in orb]],dtype='int64')
 return A,orb,ps,weight
def go(groupname,jlo,jhi,klim,tm,min_k=0,attempts=100):
 A0,grp,ps,weights=build(groupname);h=len(weights);weights=np.array(weights);jorder=list(range(jlo,jhi+1));print('group',groupname,len(ps),len(grp),flush=True)
 for j in jorder:
  k0=113*j%140
  prior=sorted(R.glob('seven_round_j%03d_k*.json'%j));maxk=min([klim]+[json.loads(x.read_text())['k']-1 for x in prior])
  for k in range(k0 if k0 else 140,maxk+1,140):
   if k<min_k:continue
   m=(k*363+j)//140;assert m*140-k*363==j;cols=[i for i,O in enumerate(grp)if len(O)<=m];A=A0[:,cols];ors=[grp[i]for i in cols];budget=3*j;opt=[i for i,w in enumerate(weights)if w<=budget];E=np.zeros(h,dtype='int64');V=[]
   def rec(z,r):
    if z==len(opt):
     if r==0:V.append(E.copy())
     return
    i=opt[z]
    for l in range(r//weights[i]+1):E[i]=l;rec(z+1,r-l*weights[i])
    E[i]=0
   rec(0,budget)
   # Raw integral congruence annihilator of A modulo each small prime, for all eligible targets at once.
   pos=[];test=np.ones(h+1,dtype='int64')
   for p in [2,3,5,7]:
    # left(A,b) returns only b-nonzero forms, hence get full left kill via applying to each coordinate.
    vv={tuple(v)for i in range(h+1)for v in left(A,np.eye(h+1,dtype='int64')[i],p)}
    if vv:pos.append((p,np.array(list(vv),dtype='int64')))
   poss=[]
   for e in V:
    y=np.array([k+z for z in e]+[m],dtype='int64')
    if any(np.any(L@y%p)for p,L in pos):continue
    try:
     for p,v in [(2,8),(3,9)]:solve_mod(A%v,y%v,p,v)
    except AssertionError:continue
    poss.append(y)
   rng=random.Random(1+j+k);rng.shuffle(poss);ok=False
   import os
   if os.getenv("SEVEN_SCAN"):
    print("screen",groupname,k,j,len(poss),flush=True);continue
   for y in poss[:attempts]:
    z=milp(np.array([sum(sum(v<0 for v in c)for c in O)for O in ors],dtype='float'),integrality=np.ones(len(ors)),bounds=Bounds(0,[m//len(O)for O in ors]),constraints=LinearConstraint(A,y,y),options={'time_limit':tm,'mip_rel_gap':1,'threads':1,'random_seed':41,'presolve':True})
    if z.x is None:continue
    x=np.rint(z.x).astype('int64');assert np.array_equal(A@x,y)and min(x)>=0
    C={c:int(b) for O,b in zip(ors,x)if b for c in O};assert sum(C.values())==m
    yall=[sum(b for c,b in C.items()if sum(c[i]for i in range(7)if s>>i&1)==1)for s in range(1,128)]
    assert min(yall)>=k;out=dict(n=7,k=k,m=m,j=j,group=groupname,planes=[dict(normal=c[:7],mult=b)for c,b in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',j,k,m,groupname,flush=True);ok=True;break
   if ok:break
if __name__=='__main__':go(sys.argv[1],*map(int,sys.argv[2:]))

~~~~~~


<a id="item-f2c91b690f32"></a>

### astra_max_plane/seven_six_fourier.py

~~~~~~py
"""Separable 4th-character capacity for the 7D 17-sheet no-cut subproblem; no integer optimizer."""
import sys,itertools,collections,math
from seven_six_nocut_reduction import S,D,R,W
I=range(8);S4=list(itertools.combinations(I,4));A=(3,12,21,12);Dd=(0,6,24,18)
def fst(v):
 d=sum(v)//2;h=[0]
 for c in v[:7]:h+=[x+c for x in h]
 C=[]
 for T in S4:
  u=sum(1<<i for i in T)
  C.append(sum((-1)**((s&u).bit_count())for s,t in enumerate(h)if t==d))
 return C
F={t:set(tuple(sorted(fst(v)))for vv in W[t].values()for v in vv)for t in W}
for no,(u,e) in enumerate(S):
 freq={D[i]:x for i,x in enumerate(u)if x};X=freq.get(A,0)-freq.get(Dd,0);E=sum(e);T=[v for v,c in freq.items()if v not in (A,Dd)for _ in range(c)];co=-6-E;Imin=48-co*-1 # required anomalies for 1 A
 vals=[]
 for w in itertools.product(*(F[t]for t in T)):
  if not w:F0=[0]*70
  else:F0=[sum(v)for v in zip(*w)]
  # Majorization of sums: sum of largest t entries ≤ sum of largest t entries of each.
  # For 17 net free 4 rows if E<42, each placed unit demands ≥(42-E), repeats demand 48; with E>=42 no exclusion here.
  best=0
  for j in range(1,71):
   top=sum(F0[-j:]); # any j chosen supports carrying net A-D >0
   best=max(best,(top+j*(E+6))//48 if (top>=j*(42-E)) else 0)
  vals.append(best)
 print(no+1,'E',E,'A−D',X,'4th freq UB',max(vals),'PASS' if max(vals)>=X else 'EXCLUDED',flush=True)

~~~~~~


<a id="item-65125038db35"></a>

### astra_max_plane/seven_six_nocut_reduction.py

~~~~~~py
"""Necessary sorted high-profile reductions before attempting the genuine n7,k6=17 feasibility.
No pointwise search here, no global exclusion claim. All operations integral given the full seven-dimensional catalogue."""
from seven_14_profiles import enum,R,qs
from itertools import combinations
from collections import Counter
D,U=enum(6,17)
used={D[i]for i in range(len(D))if any(u[i]for u in U)}
W={t:{}for t in used}
for l in list((R/'seven_augmented_orbits.tsv').open())[1:]:
 den,a,_,_=l.strip().split('\t');a=tuple(map(int,a.split()));den=int(den)
 zz=[0]
 for v in a[:7]:zz+=[x+v for x in zz]
 hit=[s for s in range(1,128)if zz[s]==den];sig=tuple(sum(min(x.bit_count(),8-x.bit_count())==t for x in hit)for t in range(1,5))
 if sig not in used:continue
 top=sum((-1)**s.bit_count()for s in hit)
 vals=[sum((-1)**s.bit_count()for s in hit if ((s>>i)^(s>>j))&1)for i,j in combinations(range(8),2)]
 W[sig].setdefault((top,min(vals),max(vals)),[]).append(a)
from itertools import product
S=[]
for u in U:
 ex=[sum(x*v[j]for x,v in zip(u,D))-6*qs[j]for j in range(4)];po=ex[1]+ex[3];ne=ex[0]+ex[2];target=po-ne-6
 v=[D[i]for i,c in enumerate(u)for _ in range(c)]
 for z in product(*[list(W[q])for q in v]):
  if sum(q[0]for q in z)!=target:continue
  low=sum(q[1]for q in z);high=sum(q[2]for q in z)
  if any(low+q[2]-q[1]>po or high+q[1]-q[2]<-ne for q in z):continue
  S.append((u,ex));break
print('100 quotient-feasible cut-free frequency types; surviving top-Walsh and two-label ranges',len(S),flush=True)

~~~~~~


<a id="item-73106785a1bc"></a>

### astra_max_plane/seven_six_paired_fourier.py

~~~~~~py
"""Joint capacity for complementary fourth Walsh probes; only necessary conditions."""
from itertools import combinations,permutations,product
from collections import Counter
from functools import cache
import seven_six_nocut_reduction as H
from seven_six_fourier import A,Dd
T=[sum(1<<i for i in v)for v in combinations(range(8),4)if 7 not in v];I4=T+[255^v for v in T];
@cache
def wal(v):
 d=sum(v)//2;q=[0]
 for u in v[:7]:q+=[k+u for k in q]
 return tuple(sum((-1)**((x&t).bit_count())for x,c in enumerate(q)if c==d)for t in I4)
def go(i):
 u,e=H.S[i];freq={H.D[j]:x for j,x in enumerate(u)if x};ac,dc=freq.get(A,0),freq.get(Dd,0);r=[t for t,c in freq.items()if t not in [A,Dd]for _ in range(c)];cand=[]
 for j,t in enumerate(r):
  w={v for L in H.W[t].values()for v in L};cand.append(sorted(w)if j==0 else sorted({q for v in w for q in permutations(v)}))
 ev=e[1]+e[3];od=e[0]+e[2];E=ev+od
 keep=[]
 for y in product(*cand):
  f=[sum(z)for z in zip(*(wal(v)for v in y))]if y else [0]*70
  options=[]
  for h,j in zip(f[:35],f[35:]):
   w=[]
   for x in range(-dc,ac+1):
    for z in range(-dc,ac+1):
     a=6+h-48*x;b=6+j-48*z
     if max(abs(a),abs(b))<=E and abs(a+b)<=2*ev and abs(a-b)<=2*od:w.append((x,z))
   options.append(tuple(w))
  st={(0,0)}
  for w in options:st={(q+max(0,x)+max(0,z),r+max(0,-x)+max(0,-z))for q,r in st for x,z in w if q+max(0,x)+max(0,z)<=ac and r+max(0,-x)+max(0,-z)<=dc}
  if any(q-r==ac-dc for q,r in st):keep.append((y,options))
 print('paired',i+1,len(keep),'/',math.prod(map(len,cand)),[(len(v),f)for v,f in Counter(keep[0][1]).items()]if keep else None,flush=True);return keep
import math
if __name__=='__main__':
 for i in (0,5,6,7,8,9,30):go(i)

~~~~~~


<a id="item-7d7d1ec763bb"></a>

### astra_max_plane/seven_small_ls.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct H{U a,b;int den,c[8];};vector<H>A;mt19937_64 rng;int k,m,steps,cap,cutcap;
int ri(int n){return rng()%n;}int pc(U v){return __builtin_popcountll(v);}
int main(int argc,char**argv){if(argc<7)return 2;k=atoi(argv[1]);m=atoi(argv[2]);rng.seed(atoll(argv[3]));steps=atoi(argv[4]);cutcap=atoi(argv[5]);string prefix=argv[6];H s;while(cin>>s.a>>s.b>>s.den){for(int&i:s.c)cin>>i;A.push_back(s);}int N=A.size();vector<int> t(128),u(N),plane(m);vector<int> pts[10000];vector<bool> cut(N);for(int i=0;i<N;i++){for(int j=1;j<128;j++)if((j<64?A[i].a>>(j):A[i].b>>(j-64))&1)pts[i].push_back(j);cut[i]=pts[i].size()==64;}
auto add=[&](int i,int delta){u[i]+=delta;for(int s:pts[i])t[s]+=delta;};auto def=[&]{int d=0;for(int j=1;j<128;j++)d+=max(0,k-t[j]);return d;};vector<int>bestp;int best=999,stale=0,rc=0;vector<int> taboo(N,-99);
for(int it=0;it<steps;it++){
 if(!it||stale>4000){fill(t.begin(),t.end(),0);fill(u.begin(),u.end(),0);fill(taboo.begin(),taboo.end(),-99);stale=0;rc++;for(int j=0;j<m;j++){int y;if(!bestp.empty()&&ri(3)>0)y=bestp[j];else do{y=ri(N);}while(cut[y]&&u[y]>=cutcap);plane[j]=y;add(y,1);}}
 int ix=ri(m),old=plane[ix];add(old,-1);U az=0,bz=0,az2=0,bz2=0,aw=0,bw=0,aa=0,bb=0;
 int strength=1+ri(4);for(int j=1;j<128;j++){U b=U(1)<<(j%64);int h=t[j];if(h<k)(j<64?az:bz)|=b;if(h<k-1)(j<64?az2:bz2)|=b;if(h==k)(j<64?aw:bw)|=b;if(ri(3)==0){if(h<=k)(j<64?aa:bb)|=b;}}
 int high=-1000000,ties=0,y=0;int pz=stale>300?9:14,pw=ri(5);int noise=stale%1000>880?7:1;bool kick=stale>100&&ri(20)==0;
 for(int i=0;i<N;i++){if(i==old||taboo[i]>it||cut[i]&&u[i]>=cutcap)continue;auto a=A[i].a,b=A[i].b;int z=(pc(a&az)+pc(b&bz))*pz+(pc(a&az2)+pc(b&bz2))*strength+(pc(a&aw)+pc(b&bw))*pw+(pc(a&aa)+pc(b&bb))*noise;if(kick)z+=ri(100);if(z>high){high=z;ties=1;y=i;}else if(z==high&&ri(++ties)==0)y=i;}
 plane[ix]=y;add(y,1);taboo[old]=it+1+ri(5);int d=def();stale++;if(d<best){best=d;bestp=plane;stale=0;cerr<<"new "<<k<<" "<<m<<" "<<it<<" "<<d<<" "<<rc<<"\n";ofstream o(prefix);o<<d<<"\n";for(int i:plane){o<<A[i].den;for(int c:A[i].c)o<<" "<<c;o<<"\n";}if(!d)return 0;}
}
}

~~~~~~
