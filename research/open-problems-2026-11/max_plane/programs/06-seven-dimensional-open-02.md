# 七维七重：已排分支与开放边界：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-25158a8e8cfe"></a>

### astra_max_plane/seven19_marked_profiles.py

~~~~~~py
"""Conditioned ranked Layer/graph/node prices. All negative statements have an independently recomputed integer dual over the actual fixed-profile native columns."""
from seven19_layers import signatures
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from functools import cache
from scipy.optimize import linprog
import sys,numpy as np,warnings,os
from seven19_double_fold import c5,merged
from seven19_graph_transfer import transfer as tr6,F as E6
warnings.filterwarnings('ignore');E=list(combinations(range(8),2));N=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);lay=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)]);P=Path(__file__).parent
def params():
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in open(sys.argv[1])];return H,I
def setup(g,H,nonunit):
 fix=set(E[i]for i in range(28)if g>>i&1);p=len(fix);r=np.array([max(0,7-sum(((u>>a)^(u>>b))&1 for a,b in fix))for u in range(1,128)]);groups={pp for pp in permutations(range(8))if set(tuple(sorted((pp[a],pp[b])))for a,b in fix)==fix};pair=sorted(fix);v0=set(range(1,128));orbs=[]
 while v0:
  u=min(v0);orb={min(v:=sum(1<<i for i in range(8)if u>>pp[i]&1),255^v)for pp in groups};v0-=orb;orbs.append(tuple(sorted(orb)))
 Q=sorted(pair);Q2=list(combinations(Q,2));use5=bool(os.environ.get('SEVEN_FOLD5'));use6=bool(os.environ.get('SEVEN_GRAPHTRANS'));T6=tr6(g) if use6 else [];C6=[sum(1<<s for s in range(1,64)if ((s>>i)^(s>>j))&1)for i,j in E6];Z=[(np.array(s)-1)for s in orbs];req=np.array([sum(r[s])for s in Z]+[int(os.environ.get("SEVEN_ACTUAL_SIX_MIN",3))-(p-1)]*p+([-2]*p if nonunit else [])+([8-p]*len(Q2) if use5 else []));L=np.array([min(s[0].bit_count(),8-s[0].bit_count())-1 for s in orbs]); 
 @cache
 def get(t):
  W=[];V=[]
  for v in H[t]:
   d,*a=v;Ss=set(permutations(a))
   while Ss:
    b=min(Ss);oo={tuple(b[j]for j in pp)for pp in groups};Ss-=oo
    # True coordinate constraints below are averaged over full graph automorphisms. A plane has fixed aggregate in each native point orbit; for an edge-typed charge we average over ALL its orientations, using the common group order as integer scaling.
    k=N@b==d;raw=[int(sum(k[s]))for s in Z];full=[]
    if use6:
     bad=False
     for ee,others,fix,targets in T6:
      vals=[0]
      for j in others:vals += [a0+b[j]for a0 in vals]
      mask=sum(1<<s for s,x in enumerate(vals)if x==d);allow=int(np.bitwise_or.reduce(targets));
      if not mask or any(((mask&~c)==0)and not (allow>>j&1)for j,c in enumerate(C6)):bad=True;break
     if bad:continue
    if nonunit:
     from seven_pack_sat import charges
    for w in oo:
     true=[];cc=[]
     for i,j in Q:
      a7=sorted([w[i]+w[j]]+[w[h]for h in range(8)if h not in(i,j)])
      true.append(int(a7==[0]*5+[d,d]))
     z5=c5((d,*w),Q)if use5 else []
     if use5 and 2 not in z5 and os.environ.get("SEVEN_ACTUAL_FIVE"):z5=[int(sorted(sum(w[i]for i in b)for b in merged(e,f))==[0]*4+[d,d])for e,f in Q2]
     if 2 in z5:break
     full.append(true+([-1*(c>0)for c in charges((d,*w),Q)]if nonunit else [])+z5)
    if len(full)!=len(oo):continue
    OO=len(groups);assert OO%len(oo)==0
    W.append([x*OO for x in raw]+[int(x)*int(OO//len(oo))for x in np.sum(full,axis=0)])
  return np.array(W,dtype=int).T if W else np.empty((len(req),0),dtype=int)
 def go(y,ec):
  mats=[get(t)for t,n in y];
  if any(not mm.shape[1] for mm in mats):return []
  F=np.hstack(mats);oo=len(groups);dem=req*oo;D=len(Z);F=np.vstack([F,-F[:D]]);d=np.r_[dem,-(req[:D]+[ec[i]for i in L])*oo];R=[n for t,n in y];Id=np.zeros((len(R),F.shape[1]));a=0;k0=[]
  for i,h in enumerate(mats):n=h.shape[1];Id[i,a:a+n]=1;k0.append(slice(a,a+n));a+=n
  # native lower residual / marked true surviving cuts / per original edge charge cap / layer-specific per-orbit excess bound
  FF=F/oo;dd=d/oo;z=linprog(np.r_[np.zeros(a),1],A_ub=np.c_[-FF,-np.ones(len(F))],b_ub=-dd,A_eq=np.c_[Id,np.zeros(len(R))],b_eq=R,bounds=(0,None),options=dict(threads=1));assert z.success
  if z.fun<1e-7:return None
  for s in [1000,100000,10000000]:
   w=np.rint(-z.ineqlin.marginals*s).astype(int);assert min(w)>=0;sc=w@F;u=d@w-sum(int(sc[sl].max())*n for sl,n in zip(k0,R))
   if u>0:return list(map(int,w))
  return None
 return go
def main(non):
 H,I=params();profiles=[]
 for k,l in enumerate(open(sys.argv[2])):
  a,b=l.split('|');pr=[(I[i],n)for i,n in (map(int,v.split(':'))for v in b.split())];profiles.append((k,pr,tuple(map(int,a.split()))))
 gs=[int(l.split()[0])for l in open(sys.argv[3])if int(l.split()[1])==3]
 import json
 out={}
 for g in gs:
  f=setup(g,H,non);left=[]
  for k,pr,e in profiles:
   y=f(pr,e)
   if y is None:left.append(k)
   else:out.setdefault(str(g),{})[str(k)]=y
  print(g,'pass',len(left),'/',len(profiles),left,flush=True)
  Path(sys.argv[4]).write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main(int(sys.argv[5]))

~~~~~~


<a id="item-c94fb992559a"></a>

### astra_max_plane/seven19_match4_exact.cpp

~~~~~~cpp
// Exact group-option integer occupations. No unknown individual row is required to be invariant under G.
#include <bits/stdc++.h>
using namespace std;const int D=13;using V=array<short,D>;vector<vector<V>>R(1300);map<pair<int,int>,vector<V>>cache;long long visits=0,sols=0;int target[D],typv[D];vector<int>qty;vector<pair<int,int>>sel;bool more=false;
vector<V>&op(int i,int n){auto key=make_pair(i,n);if(cache.count(key))return cache[key];auto&os=cache[key];V v{};auto f=[&](auto&&r,int lo,int h)->void{if(!h){os.push_back(v);return;}for(int j=lo;j<R[i].size();j++){for(int k=0;k<D;k++)v[k]+=R[i][j][k];r(r,j,h-1);for(int k=0;k<D;k++)v[k]-=R[i][j][k];}};f(f,0,n);sort(os.begin(),os.end());os.erase(unique(os.begin(),os.end()),os.end());return os;}
int main(int ac,char**av){ifstream f(av[1]);for(int&i:target)f>>i;int n;f>>n;for(;n--;){int i,N;f>>i>>N;R[i].resize(N);for(auto&v:R[i])for(auto&x:v)f>>x;}int m;f>>m;for(int k=0;k<m;k++){int id,nn;f>>id>>nn;vector<pair<int,int>>pr(nn);for(auto &[i,c]:pr)f>>i>>c;sort(pr.begin(),pr.end(),[&](auto a,auto b){return op(a.first,a.second).size()<op(b.first,b.second).size();});vector<array<int,D>>upper(nn+1);for(int i=nn-1;i>=0;i--){auto&v=op(pr[i].first,pr[i].second);upper[i]=upper[i+1];for(int d=0;d<D;d++){int h=-100000;for(auto&z:v)h=max(h,(int)z[d]);upper[i][d]+=h;}}
 V v{};long long cases=0;auto dfs=[&](auto&&r,int i)->void{visits++;for(int d=0;d<D;d++)if(v[d]+upper[i][d]<target[d])return;if(i==nn){cases++;return;}for(auto&x:op(pr[i].first,pr[i].second)){for(int d=0;d<D;d++)v[d]+=x[d];r(r,i+1);for(int d=0;d<D;d++)v[d]-=x[d];}};dfs(dfs,0);if(cases)cout<<id<<" "<<cases<<"\n";sols+=cases;}cerr<<"profiles "<<m<<" occupation-nodes "<<visits<<" feasible "<<sols<<"\n";}

~~~~~~


<a id="item-bf3a64b9acd9"></a>

### astra_max_plane/seven19_match4_native.py

~~~~~~py
"""Native 127-row all-actual-columns replay for matching-orbit occupancy subcases. The leaf defaults to complete geometry, never assumes a symmetric cover."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
from collections import defaultdict
import json,sys,numpy as np,subprocess,os,tempfile
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven19_match4_orbits import E,C,W,X,R,pk
from seven_pack_sat import charges
F=list(combinations(range(8),2));g=sum(1<<F.index(e)for e in E);P=Path(__file__).parent;la=np.array([min(i.bit_count(),8-i.bit_count()) for i in range(1,128)])
def fit(Table,orb,opfile,out,cap,range_=(0,10000000)):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(Table).read_text().splitlines()];J=json.loads(Path(orb).read_text());O=J['options'];cases=[(int(z[0]),[tuple(map(int,p.split(':')))for p in z[1:]])for l in Path(opfile).read_text().splitlines()if(z:=l.split())];inter={i for k,l in cases for i,j,n in l};target=forbidden_fold(g);target=np.array([[(u>>i)&1 for u in target]for i in range(1,128)],dtype=np.int16);blk=[]
 for t in (1,2,3,4):
  for es in combinations(E,t):blk.append(([tuple([i for i in range(8)if not any(i in e for e in es)])]+list(es),t))
 def query(V): # one representative per graph orbit for aggregate, ordered features for the specified exact rows
  sizes=[];real=[];bad=np.zeros(len(V),dtype=bool)
  for t in (1,2,3,4):
   zz=[]
   for es in combinations(E,t):
    singles=[i for i in range(8)if not any(i in e for e in es)];mb=np.c_[V[:,np.array(singles,dtype=int)+1],np.stack([V[:,i+1]+V[:,j+1]for i,j in es],axis=1)];srt=np.sort(mb,axis=1);zz.append(np.all(srt[:,:-2]==0,axis=1)&np.all(srt[:,-2:]==V[:,:1],axis=1))
    if t<=2:
     sx=np.array([[v>>i&1 for i in range(8-t)]for v in range(1,1<<(8-t))],dtype=int);bad|=~np.any(sx@mb.T==V[:,0],axis=0)
   real+=zz;sizes.append(np.sum(zz,axis=0))
  return np.array(sizes).T,np.stack(real,axis=1),bad
 @cache
 def get(i):
  rows=[]
  for d,*a in H[I[i]]:rows.extend((d,*v)for v in set(permutations(a)))
  V=np.array(rows,dtype=np.int16);A=(X@V[:,1:].T==V[:,0]).T;# native forbidden common cells test
  # Merging empty rows + nonunit degree 2 was already included in the orbit table; game-independent forbidden folds can only delete more here.
  ok=np.all(A.astype(np.int16)@target>0,axis=1);A=A[ok];V=V[ok]
  if not len(V):return {}
  m,H0,bad=query(V);C6=np.array([charges(tuple(v),E)for v in V],dtype=np.int8);ok=~bad&(np.max(C6,axis=1)<2)
  V,A,m,H0,C6=V[ok],A[ok],m[ok],H0[ok],C6[ok];W=np.c_[A@C.T,m,-(C6>0).sum(axis=1)];keys={tuple(x):j for j,x in enumerate(O[str(i)])};which=np.array([keys[tuple(x)] for x in W]);return {j:(V[which==j],A[which==j],H0[which==j],C6[which==j])for j in range(len(keys))if np.any(which==j)}
 out=Path(out);out.mkdir(exist_ok=True,parents=True);threshold=np.array([3]*4+[4]*6+[6]*4+[5]);assert len(threshold)==15
 def run(bid,k,L):
  loc=out/f'{bid:05d}.log'
  if loc.exists():return
  vv=[];aa=[];hh=[];cc=[];T=[];q=[];rec=J['profiles'][k][0]
  for t,(i,j,n)in enumerate(L):
   d=get(i)
   if j not in d:loc.write_text('NO missing required native geometry orbit\n');return
   v,a,h,c=d[j];vv.append(v);aa.append(a);hh.append(h);cc.append(c);T.extend([t]*len(v));q.append(n)
  V=np.concatenate(vv);A=np.concatenate(aa).astype(np.int16);H1=np.concatenate(hh).astype(np.int16);C6=np.concatenate(cc);G=np.array(T);q=np.array(q);lows=R;ups=R+np.array(rec)[la-1];U=q[G];w=np.c_[A,-A,H1,-(C6>0).astype(np.int16)].T.astype(int);D=np.r_[lows,-ups,threshold,[-2]*4]
  for n in range(4):
   on=U>0;st=[G==i for i in range(len(q))]
   if any(not np.any(on&s)for s in st):loc.write_text('NO no required group\n');return
   vals=np.stack([w[:,on&s].max(axis=1)for s in st],axis=1);b=vals@q-D
   if min(b)<0:loc.write_text('NO per-occupancy capacity\n');return
   for row,rr,mt in zip(w,b,vals):
    fee=mt[G]-row;U=np.minimum(U,np.where(fee>0,rr//np.maximum(1,fee),15))
   if np.array_equal(on,U>0):break
  ix=np.flatnonzero(U);lo=w[:,ix].min(axis=1);w-=lo[:,None];D-=15*lo;alive=D>0;w,D=w[alive],D[alive];Z=np.packbits(np.c_[A,np.zeros(len(A),dtype=np.int16)],axis=1,bitorder='little').view('<u8')
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   dest=Path(td)/'in';
   with dest.open('w')as fd:
    print(g,15,len(ix),len(w),len(q),file=fd);print(*(map(int,os.environ['SEVEN_MATCH_ORDER'])if os.environ.get('SEVEN_MATCH_ORDER')else range(8)),file=fd);print(*R,file=fd);print(*D,file=fd);print(*q,file=fd)
    for h in ix:print(h,U[h],G[h],*V[h],*Z[h],*w[:,h],file=fd)
   st=subprocess.run([os.environ.get('SEVEN_MATCH_EXE','/tmp/s19paired7'),dest,'100000000',str(cap)],capture_output=True,text=True,check=True).stdout
   if 'YES'in st:
    ids=list(map(int,next(l for l in st.splitlines()if l.startswith('YES ')).split()[1:]));assert len(ids)==15 and min(A[ids].sum(axis=0)-R)>=0;full=[(1,*(int(i in e)for i in range(8)))for e in E]+[tuple(map(int,V[j]))for j in ids];print('VERIFIED ORIGINAL WITNESS',full,flush=True);(P/'certificate_examples/small7_k7_m19_match4.json').write_text(json.dumps(full)+'\n')
   loc.write_text(st)
  print(bid,k,loc.read_text().strip(),flush=True)
 for bid,(k,l)in enumerate(cases):
  if range_[0]<=bid<range_[1]:run(bid,k,l)
if __name__=='__main__':fit(*sys.argv[1:5],int(sys.argv[5]),tuple(map(int,sys.argv[6:8]))if len(sys.argv)>6 else (0,10000000))

~~~~~~


<a id="item-32cbbd26e9f7"></a>

### astra_max_plane/seven19_match4_orbits.py

~~~~~~py
"""Next search (not an assumed result): integral grouping of 4-cut perfect-matching sheet types by its whole graph automorphism group. No symmetry imposed on actual sheet multiplicities."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
from collections import defaultdict
import sys,numpy as np
from seven19_layers import signatures
from seven_pack_sat import charges
E=((0,1),(2,3),(4,5),(6,7));G=297024
def pk(s):
 q=[(s>>i&1)+(s>>j&1)for i,j in E];a=tuple(sorted(q));b=tuple(sorted(2-v for v in q));return min(a,b)
P=sorted({pk(s)for s in range(1,128)});C=np.array([[int(pk(s)==k) for s in range(1,128)]for k in P]);X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);R=np.array([7-sum(((s>>i)^(s>>j))&1 for i,j in E)for s in range(1,128)]);W=[(1,3),(2,4),(3,4),(4,4)]
def main(tab,profiles,out):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tab).read_text().splitlines()];pr=[(list(map(int,a.split())),[tuple(map(int,el.split(':')))for el in b.split()])for a,b in(l.split('|')for l in Path(profiles).read_text().splitlines())]
 @cache
 def opt(i):
  A=set()
  for (d,*v) in H[I[i]]:
   v=tuple(v)
   for pairs in {tuple(sorted(tuple(sorted(p[2*j:2*j+2]))for j in range(4)))for p in set(permutations(v))}:
    b=sum(pairs,()); hit=X@b==d;val=tuple(map(int,C@hit));marks=[];bad=False
    for z,k in W:
     true=0
     for e in combinations(range(4),z):
      vals=sorted([sum(pairs[j])for j in e]+[u for j in range(4)if j not in e for u in pairs[j]])
      sums={0}
      for u in vals:sums|={x+u for x in list(sums)}
      # Only first two contractions attain the lower-dimensional optimal size, so an empty restriction is fatal there, but not necessarily after >=3.
      if d not in sums and z<=2:bad=True
      true+=int(vals==[0]*(6-z)+[d,d])
     marks.append(true)
    ch=charges((d,*b),E)
    if bad or 2 in ch:continue
    A.add(val+tuple(marks)+(-sum(a>0 for a in ch),))
  return sorted(A)
 import json
 L={i:opt(i)for i in sorted({i for _,l in pr for i,n in l})};d=(C@R).tolist()+[12,24,24,5,-8];Path(out).write_text(json.dumps(dict(groups=P,layers=[min(sum(k),8-sum(k))for k in P],target=d,options=L,profiles=pr),separators=(',',':')));print('profiles',len(pr),'types',len(L),'options',sum(len(v)for v in L.values()),'coordinates',len(d),flush=True)
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-678f84e921c0"></a>

### astra_max_plane/seven19_match4_replay.py

~~~~~~py
"""Complete cold certificate replay for the 4-disjoint-actual-cuts graph in 7D, 19 sheets 7-fold. No floating LP and no presaved negative search log read. Run in a fresh temp folder."""
from pathlib import Path
from itertools import permutations
from collections import Counter
import os,subprocess,sys,numpy as np,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 for k in ('SEVEN_CHAIN_STOP','SEVEN_MATCH_ORDER'):env.pop(k,None)
 def run(q,fd=None):return subprocess.run(list(map(str,q)),cwd=w,env=env,check=True,stdout=fd)
 def exe(q,src):
  ex=w/q
  if not ex.exists()or src.stat().st_mtime>ex.stat().st_mtime:
   sp=w/(q+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','--param','ggc-min-expand=12','--param','ggc-min-heapsize=8000','-O2','-std=c++17',sp,'-o',ex])
  return ex
 cat=P/'seven_augmented_orbits.tsv';run([exe('cramer',P/'seven19_cramer_catalog.cpp'),cat]);charge=w/'charge';env['SEVEN_CHARGE_PATH']=str(charge)
 with charge.open('w')as f:run([exe('make-charge',P/'seven_projected_charge.cpp'),cat,S/'classes.txt'],f)
 tbl=w/'walsh-tables';prof=w/'profiles';jpath=w/'graph-options.json';inp=w/'aggregate.in';ocs=w/'occupations'
 run([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with prof.open('w')as f:run([exe('walsh',P/'seven19_walsh_fast.cpp'),4,tbl],f)
 assert len(prof.read_text().splitlines())==850
 run([sys.executable,P/'seven19_match4_orbits.py',tbl,prof,jpath]);J=json.loads(jpath.read_text());assert len(J['options'])==179 and sum(map(len,J['options'].values()))==2297
 with inp.open('w')as f:
  print(*J['target'],len(J['options']),file=f)
  for i,l in J['options'].items():
   print(i,len(l),file=f)
   for op in l:print(*op,file=f)
  print(len(J['profiles']),file=f)
  for k,(ex,L)in enumerate(J['profiles']):print(k,len(L),*(q for j in L for q in j),file=f)
 with ocs.open('w')as f:run([exe('occup',P/'seven19_match_occup.cpp'),inp],f)
 sols=ocs.read_text().splitlines();assert len(sols)==391 and len({int(s.split()[0])for s in sols})==80
 raw=w/'indexed.cpp';pp=w/'paired.cpp';run([sys.executable,P/'seven19_chain_fast.py',raw]);run([sys.executable,P/'seven19_paired_chain.py',raw,pp]);ex=os.environ.get('SEVEN_MATCH_OVERRIDE')or exe('true-chain',pp);env['SEVEN_MATCH_EXE']=str(ex)
 # Probe two independent occupancy labels, capacities 1, different real geometries.
 eqs=sorted(set(permutations((-1,0,0,0,0,1,1,1))))[::12][:25];X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);A=X@np.array(eqs).T==1
 chosen=[0,2,4,7,9];D=A[:,chosen].sum(axis=1);g=138420225;test=w/'positive-control'
 with test.open('w')as f:
  print(g,5,len(eqs),0,2,file=f);print(*range(8),file=f);print(*D,file=f);print('',file=f);print(3,2,file=f)
  for i,v in enumerate(eqs):
   m=sum(1<<k for k,b in enumerate(A[:,i])if b);print(i,1,i%2,1,*v,m%(1<<64),m>>64,file=f)
 z=subprocess.run([ex,test,'900000','9000000'],capture_output=True,text=True,env=env,check=True);sel=list(map(int,next(s for s in z.stdout.splitlines()if s.startswith('YES ')).split()[1:]));assert len(set(sel))==len(sel)==5 and sum(i%2 for i in sel)==2 and min(A[:,sel].sum(axis=1)-D)>=0
 dst=w/'original-target';run([sys.executable,P/'seven19_match4_native.py',tbl,jpath,ocs,dst,'700000000'])
 fs=list(dst.glob('*.log'));assert len(fs)==391
 for f in fs:
  parts=f.read_text().split();assert 'NO'in parts and not {'YES','OPEN'}.intersection(parts),f
 print('PASS: four disjoint true cuts excluded; 850 complete layer profiles, 391 original-label trees, positive with two exact quotas',flush=True)
if __name__=='__main__':main(sys.argv[1])

~~~~~~


<a id="item-374de565c8d7"></a>

### astra_max_plane/seven19_match_occup.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <utility>
using namespace std;const int D=13;using V=array<int,D>;struct Op{V v;vector<pair<int,int>>q;};vector<vector<V>>R(1300);map<pair<int,int>,vector<Op>>cache;long long visits=0,sols=0;int target[D];
vector<Op>&op(int i,int n){auto key=make_pair(i,n);if(cache.count(key))return cache[key];auto&os=cache[key];V v{};vector<int>m(R[i].size());auto f=[&](auto&&r,int lo,int h)->void{if(!h){Op z{v};for(int j=0;j<m.size();j++)if(m[j])z.q.emplace_back(j,m[j]);os.push_back(move(z));return;}for(int j=lo;j<R[i].size();j++){for(int k=0;k<D;k++)v[k]+=R[i][j][k];m[j]++;r(r,j,h-1);m[j]--;for(int k=0;k<D;k++)v[k]-=R[i][j][k];}};f(f,0,n);return os;}
int main(int ac,char**av){ifstream f(av[1]);for(int&i:target)f>>i;int n;f>>n;for(;n--;){int i,N;f>>i>>N;R[i].resize(N);for(auto&v:R[i])for(auto&x:v)f>>x;}int m;f>>m;for(int k=0;k<m;k++){int id,nn;f>>id>>nn;vector<pair<int,int>>pr(nn);for(auto &[i,c]:pr)f>>i>>c;sort(pr.begin(),pr.end(),[&](auto a,auto b){return op(a.first,a.second).size()<op(b.first,b.second).size();});vector<array<int,D>>upper(nn+1);for(int i=nn-1;i>=0;i--){auto&v=op(pr[i].first,pr[i].second);upper[i]=upper[i+1];for(int d=0;d<D;d++){int h=-100000;for(auto&z:v)h=max(h,z.v[d]);upper[i][d]+=h;}}
 V v{};vector<const Op*>pick;auto dfs=[&](auto&&r,int i)->void{visits++;for(int d=0;d<D;d++)if(v[d]+upper[i][d]<target[d])return;if(i==nn){cout<<id;for(int j=0;j<nn;j++)for(auto [u,m]:pick[j]->q)cout<<' '<<pr[j].first<<':'<<u<<':'<<m;cout<<'\n';sols++;return;}for(auto&x:op(pr[i].first,pr[i].second)){for(int d=0;d<D;d++)v[d]+=x.v[d];pick.push_back(&x);r(r,i+1);pick.pop_back();for(int d=0;d<D;d++)v[d]-=x.v[d];}};dfs(dfs,0);}cerr<<"profiles "<<m<<" occupation-nodes "<<visits<<" feasible "<<sols<<"\n";}

~~~~~~


<a id="item-c0b83e11afd7"></a>

### astra_max_plane/seven19_matching_export.py

~~~~~~py
from pathlib import Path
import sys,json,numpy as np
from seven19_survivor_conflicts import data
def do(ty,dr,gg,mm,out,want,override=None):
 r=Path(dr);g=int(gg);m=int(mm);d=r/(f'{ty}-back-g{g}-m{m}'if override is None else override);A,I,E,U,lab=data(ty,r);ys=[np.array(json.loads(f.read_text()),dtype='i')for f in sorted(d.glob('y*.json'))];p=Path(out);f=p.open('w');print(int(ty=='P'),g,m,len(ys),int(want),file=f)
 for y in ys:
  es=[(k,sum(1<<s for s in ss),int(v))for (k,ss),v in zip(lab,y[142:])if v];print(*y[:142],len(es),file=f)
  for a in es:print(*a,file=f)
 f.close();print('exported',p,len(ys),flush=True)
if __name__=='__main__':do(*sys.argv[1:])

~~~~~~


<a id="item-1c2daea5a850"></a>

### astra_max_plane/seven19_matching_hull.py

~~~~~~py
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

~~~~~~


<a id="item-31a4c7f9c034"></a>

### astra_max_plane/seven19_matching_native.py

~~~~~~py
"""Finite necessary nine-sheet backbones for the two 5-cut matched trees. For each matching fold designate three actual newly genuine rows. Distinct slots and within-fold cut simplicity mean one of the enumerated partial systems occurs in any genuine cover; a given actual system may have several descriptions."""
from pathlib import Path
import numpy as np,sys,itertools,collections
from seven19_survivor_conflicts import data
from itertools import combinations

def build(ty,r):
 A,I,E,cap,ds=data(ty,r);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];e7=list(combinations(range(7),2));S=np.arange(1,128,dtype=int);AA=A[I];raw=[int(a)+(int(b)<<64)for a,b in AA['mask']];F=AA['flag'];labs=[(u,v)for u,v in combinations(range(8),2)];cg=[];C=[];out=[]
 for k in range(3):
  aa,bb=G[k];dia=sum(1<<m for m in range(1,128)if ((m>>aa^m>>bb)&1)==0);blocks=[(j,)for j in range(8)if j not in(aa,bb)]+[(aa,bb)];loc={v:i for i,c in enumerate(blocks)for v in c};old={tuple(sorted((loc[a],loc[b])))for j,(a,b)in enumerate(G)if j!=k};hc=[dia&sum(1<<m for m in range(1,128)if (m>>blocks[a][0]^m>>blocks[b][0])&1)for a,b in e7];ids=[i for i,f in enumerate(F)if (int(f)>>k)&1];ec={i:e7[hc.index(raw[i]&dia)]for i in ids};valid=[]
  for j in combinations(ids,3):
   e=old|set(ec[i]for i in j)
   if len(e)!=7 or any(all(v in e for v in combinations(t,2))for t in combinations(range(7),3)):continue
   valid.append(j)
  out.append(valid);print(ty,k,'options',len(ids),'edges',len(set(ec.values())),'triangle-free suitable triples',len(valid),flush=True)
 print('total geometric triple triplets',np.prod([len(z)for z in out],dtype=np.int64),flush=True);return AA,raw,out
if __name__=='__main__':build(*sys.argv[1:])

~~~~~~


<a id="item-863461e93bf1"></a>

### astra_max_plane/seven19_matching_pairs.py

~~~~~~py
"""Conditional exact point-price relaxation for two fixed matched triples; every strictly priced pair NO is valid for the full unprojected 7D cover. Target '-' consumes whichever central-three families are still unresolved in the one-fixed stage."""
from seven19_matching_hull import init
from pathlib import Path
import numpy as np,json,sys,os,time
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix

def go(ty,dr,gg,mm,target='-',stop='30000'):
 r=Path(dr);g,mode=int(gg),int(mm);D,W,cs,cent,counts,oracle,ft,cf=init(ty,dr,mode,g);A,I,ST,GA,LX=cf;pr=r/f'{ty}-back-g{g}-m{mode}';pred=r/f'{ty}-back2-g{g}-m{mode}';pred.mkdir(exist_ok=True);src=sorted(pr.glob('y*.json'));old=sorted(pred.glob('y*.json'));C=sorted(set(range(len(W[1])))&set(cent)&set((json.loads((pr/'left').read_text())if target=='-'else list(map(int,target.split(','))))));pool=set(range(0,len(W[2]),max(1,len(W[2])//18)));ds=[set()for t in counts];start=time.monotonic();D0=np.zeros((len(C),len(W[0])),dtype=bool);fr=[];ww=len(old)
 def add(y):
  b,s=oracle(y);v=[q@y for q in W];mt=int(v[2].max());pool.add(int(v[2].argmax()));
  for k,q in enumerate(s):ds[k].add(q)
  cost=int(y@D)-mt-sum(a*t for a,t in zip(b,counts));return cost-np.add.outer(v[1][C],v[0]);
 add(np.zeros(len(D),dtype='i'))
 for p in src+old:D0|=add(np.array(json.loads(p.read_text()),dtype='i'))>0
 print('complete native 2-triple starts',C,'by center',[(j,int((~D0[i]).sum()))for i,j in enumerate(C)],'saved',len(src),len(old),'time',round(time.monotonic()-start,1),flush=True);count=0
 def witness(ii,hh,var,ss,ds0):
  val=np.rint(var).astype(int)
  if any(abs(var-val)>1e-8)or sum(val)!=1+sum(counts):return False
  rem=[];left=list(val);front=left[:len(ss)];left=left[len(ss):];b=[I[i] for k,z in enumerate(front)for _ in range(z)for i in cs[2][ss[k]]];assert len(b)==3;sel=[I[i] for i in cs[1][ii]]+[I[i]for i in cs[0][hh]]+b
  for h,d in zip(ds0,counts):
   z=left[:len(h)];left=left[len(h):];assert sum(z)==d;sel += [int(h[j])for j,n in enumerate(z)for _ in range(n)]
  assert not left and len(sel)==14;pts=np.arange(1,128);RR=A[sel];X=np.unpackbits(RR['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];coverage=X.sum(axis=0)+sum((pts>>a^pts>>b)&1 for a,b in GA);assert coverage.min()>=7;sol={'tree':ty,'edges':GA,'native_mask_hex':[hex(int(a)+(int(b)<<64))for a,b in RR['mask']],'coverage':coverage.tolist()};(pred/'WITNESS.json').write_text(json.dumps(sol));print('NATIVE REAL 19/7 WITNESS',ii,hh,flush=True);return True
 for i,c in enumerate(C):
  for k in range(len(W[0])):
   if D0[i,k]:continue
   if count>=int(stop):break
   rhs=D-W[0][k]-W[1][c];count+=1
   for it in range(160):
    ss=np.array(sorted(pool),dtype=int);ds0=[np.array(sorted(v),dtype=int)for v in ds];groups=[W[2][ss]]+[ft(z)for z in ds0];qs=[1,*counts];n=sum(map(len,groups));eq=np.zeros((len(qs),n+1));ix=0
    for jj,a in enumerate(groups):eq[jj,ix:ix+len(a)]=1;ix+=len(a)
    X=np.concatenate(groups);ans=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(np.c_[-X.T,-np.ones(len(rhs))]),b_ub=-rhs,A_eq=csc_matrix(eq),b_eq=qs,bounds=(0,None),method='highs');assert ans.success
    if ans.fun<1e-8:
     if witness(c,k,ans.x[:-1],ss,ds0):return
     fr.append((c,k));print('fractional pair',c,k,it,'progress',int(D0.sum()),len(fr),flush=True);break
    y=np.rint(-ans.ineqlin.marginals*2e6).clip(0,None).astype('i');cap=add(y);new=(cap>0)&~D0
    if new.any():(pred/f'y{ww:05}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));ww+=1;D0|=new;print('pair price',c,k,it,'new',int(new.sum()),'left',int((~D0).sum()),'gap',int(cap[new].min()),flush=True)
    if D0[i,k]:break
  if count>=int(stop):break
 status={str(c):np.flatnonzero(~D0[i]).tolist()for i,c in enumerate(C)};(pred/'open.json').write_text(json.dumps(status,separators=(',',':')));(pred/'relaxed.json').write_text(json.dumps(fr));print('summary pairs',int(D0.sum()),len(fr),int((~D0).sum()),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-8334e1fec6ed"></a>

### astra_max_plane/seven19_matching_verify.cpp

~~~~~~cpp
// Native cold replay for the 9+5 matched-backbone lemma: recovers all true edges, all fold events and the real projected dimension from incidence sets, rather than normalization equations or matrix LP statuses.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <climits>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <vector>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
using namespace std;using U=uint64_t;using M=array<U,2>;using Edge=array<int,2>;using Tri=array<int,3>;struct __attribute__((packed)) D{U lo,hi;uint16_t base,fl;};int pc(U x){return __builtin_popcountll(x);}void setb(M&x,int i){x[i/64]|=U(1)<<(i%64);}bool test(M x,int i){return (x[i/64]>>(i%64))&1;}bool same(int x,Edge e){return ((x>>e[0]^x>>e[1])&1)==0;}M cap(M a,M b){return {a[0]&b[0],a[1]&b[1]};}int count(M a){return pc(a[0])+pc(a[1]);}vector<Edge> f;int eidx(int a,int b){if(a>b)swap(a,b);return find(f.begin(),f.end(),Edge{a,b})-f.begin();}bool triangle(int m){for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(m>>eidx(i,j)&1)for(int k=j+1;k<7;k++)if((m>>eidx(i,k)&m>>eidx(j,k))&1)return true;return false;}struct Spec{int idx;array<int,5> e;};
int main(int ac,char**av){assert(ac>=3);ifstream pr(av[2]);int isp,g,mode,K,want;pr>>isp>>g>>mode>>K>>want;assert((isp==0||isp==1)&&g>=0&&g<=2&&K>=1);vector<Edge>G={{0,1},{2,3},{4,5},{0,2},{isp?3:2,4}};for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)f.push_back({i,j});array<int,5>old{};array<array<M,21>,5>cut{};array<M,15>fold{};array<int,142>dem{};for(int j=0;j<5;j++){auto[a,b]=G[j];vector<int>blk,loc(8);for(int i=0;i<8;i++)if(i!=a&&i!=b)blk.push_back(i);blk.push_back(a);for(int i=0;i<7;i++)loc[blk[i]]=i;loc[b]=6;for(int k=0;k<5;k++)if(k!=j)old[j]|=1<<eidx(loc[G[k][0]],loc[G[k][1]]);for(int s=1;s<128;s++)if(same(s,G[j])){setb(fold[j],s);for(int i=0;i<21;i++)if(!same(s,{blk[f[i][0]],blk[f[i][1]]}))setb(cut[j][i],s);}}
 int w=5;for(int j=0;j<5;j++)for(int k=j+1;k<5;k++)fold[w++]=cap(fold[j],fold[k]);for(int s=1;s<128;s++){dem[s-1]=7;for(auto e:G)dem[s-1]-=!same(s,e);}for(int s=127;s<142;s++)dem[s]=s<132?3:4;
 int fd=open(av[1],O_RDONLY);struct stat st{};assert(fd>=0&&!fstat(fd,&st)&&st.st_size%20==0);const int N=st.st_size/20;assert((isp?7855354:7875982)==N);auto D0=(D*)mmap(nullptr,st.st_size,PROT_READ,MAP_PRIVATE,fd,0);assert(D0!=MAP_FAILED);array<int,16>lift{};for(int m=0;m<16;m++){int s=(m&8)?64:0;for(int j=0;j<3;j++)if(m>>j&1)s|=3<<(2*j);lift[m]=s;}vector<Spec>spec;map<M,int>sid;int nprice=0,covered=0;vector<Tri> endpoint;if(ac>3){ifstream ef(av[3]);Tri z;while(ef>>z[0]>>z[1]>>z[2])endpoint.push_back(z);assert(!endpoint.empty());}vector<int>ea(endpoint.size(),1);int eclosed=0;for(int i=0;i<N;i++){auto&d=D0[i];M raw={d.lo,d.hi};int h=0,fl=0;for(int m=1;m<16;m++)if(test(raw,lift[m]))h|=1<<m;assert(h==d.base&&h);for(int j=0;j<15;j++){int z=count(cap(raw,fold[j])),mx=j<5?32:16;assert(z<=mx);if(z==mx)fl|=1<<j;}assert(fl==d.fl);if(fl&31){Spec t;t.idx=i;t.e.fill(-1);for(int j=0;j<5;j++)if(fl>>j&1){M one=cap(raw,fold[j]);int q=find(cut[j].begin(),cut[j].end(),one)-cut[j].begin();assert(q<21&&!(old[j]>>q&1));t.e[j]=q;}assert(!sid.count(raw));sid[raw]=spec.size();spec.push_back(t);}}
 vector<vector<Tri>>T(3);array<map<Tri,int>,3>tid;for(int j=0;j<3;j++){vector<int>ix;for(int s=0;s<spec.size();s++)if(spec[s].e[j]>=0)ix.push_back(s);for(auto a:ix)for(auto b:ix)if(a<b)for(auto c:ix)if(b<c){int gr=old[j]|(1<<spec[a].e[j])|(1<<spec[b].e[j])|(1<<spec[c].e[j]);if(pc(gr)!=7||triangle(gr))continue;auto q=Tri{a,b,c};tid[j][q]=T[j].size();T[j].push_back(q);}}
 // Distinct designated slots: each matching-trigger row has exactly one of the three matching bits. Traces obtained from the folded 6D catalogue need only be simple and triangle free here (we do not use any unavailable extra 7/8-edge classification).
 for(auto&t:spec)assert(pc(D0[t.idx].fl&7)<=1);vector<array<int,8>> perms(1,array<int,8>{0,1,2,3,4,5,6,7});auto sw=perms[0];swap(sw[6],sw[7]);perms.push_back(sw);if(mode!=0&&mode!=2){auto re=isp?array<int,8>{4,5,3,2,0,1,6,7}:array<int,8>{4,5,2,3,0,1,6,7};perms.push_back(re);swap(re[6],re[7]);perms.push_back(re);}vector<vector<int>> trans;for(auto p:perms){vector<int>ri;for(auto t:spec){M x{},a={D0[t.idx].lo,D0[t.idx].hi};for(int s=1;s<128;s++)if(test(a,s)){int v=0;for(int k=0;k<7;k++)if(s>>k&1)v|=1<<p[k];if(v&128)v=255^v;setb(x,v);}ri.push_back(sid.at(x));}vector<int>v;for(auto z:T[1]){for(int&i:z)i=ri[i];sort(z.begin(),z.end());v.push_back(tid[1].at(z));}trans.push_back(v);}vector<int>alive(T[1].size(),1);int total=T[1].size();long long mingap=LLONG_MAX;for(int n=0;n<K;n++){array<int,142>y{};for(int&i:y){pr>>i;assert(0<=i&&i<=2000000);}long long rhs=0;for(int i=0;i<142;i++)rhs+=(long long)y[i]*dem[i];array<array<int,21>,5>pen{};int neq;pr>>neq;for(int z=0;z<neq;z++){int i,set,ww;pr>>i>>set>>ww;assert(i>=0&&i<5&&ww>0&&ww<=2000000);int nn=pc(set);assert(nn>=1&&nn<=3&&set>0&&set<(1<<21)&&!(old[i]&set));if(nn>1)assert(triangle(set|old[i]));rhs-=(long long)ww*(nn==1?1:nn-1);for(int j=0;j<21;j++)if(set>>j&1)pen[i][j]+=ww;}
 int lut[16][256]{};static int fs[32768];for(int a=0;a<16;a++)for(int b=1;b<256;b++){int s=a*8+__builtin_ctz(b);lut[a][b]=lut[a][b&(b-1)]+(s?y[s-1]:0);}for(int b=1;b<32768;b++)fs[b]=fs[b&(b-1)]+y[127+__builtin_ctz(b)];vector<int>sp(spec.size());int is=0,cn=INT_MIN,role=INT_MIN;for(int i=0;i<N;i++){auto&d=D0[i];const unsigned char*b=(const unsigned char*)&d;int v=fs[d.fl];for(int u=0;u<16;u++)v+=lut[u][b[u]];if(d.fl&31){assert(spec[is].idx==i);for(int j=0;j<5;j++)if(spec[is].e[j]>=0)v-=pen[j][spec[is].e[j]];sp[is++]=v;}if((d.fl&7)&&mode>=-1){if(mode>=0&&(d.fl>>mode&1))role=max(role,v);continue;}const bool cut4=pc(d.base)==8;if(!cut4)cn=max(cn,v);if(mode<0&&(cut4||mode==-3))role=max(role,v);}assert(is==spec.size());vector<vector<int>>ar(3);for(int j=0;j<3;j++)for(auto t:T[j])ar[j].push_back(sp[t[0]]+sp[t[1]]+sp[t[2]]);long long reserve=(long long)(5-g)*cn+(long long)g*role;long long need=rhs-reserve-*max_element(ar[0].begin(),ar[0].end())-*max_element(ar[2].begin(),ar[2].end());if(!endpoint.empty()){for(int ep=0;ep<endpoint.size();ep++)if(ea[ep]){auto[c,a,b]=endpoint[ep];long long v=(long long)ar[0].at(a)+ar[1].at(c)+ar[2].at(b);if(rhs>v+reserve){ea[ep]=0;eclosed++;mingap=min(mingap,rhs-v-reserve);}}nprice++;if(eclosed==endpoint.size())break;continue;}for(int j=0;j<total;j++)if(alive[j]&&need>ar[1][j]){mingap=min(mingap,need-ar[1][j]);for(auto&p:trans)if(alive[p[j]])alive[p[j]]=0,covered++;}nprice++;if(covered==total)break;}
 if(!endpoint.empty()){cout<<"COLD native exact last five slots: "<<eclosed<<" of "<<endpoint.size()<<" fully designated 9-row backbones out; minimum strict integer gap "<<mingap<<" prices "<<nprice<<endl;if(want>=0)assert(endpoint.size()-eclosed==want);return 0;}int o=0,reach=0;vector<int> remain;for(int j=0;j<total;j++){int lo=j;for(auto&p:trans)lo=min(lo,p[j]);if(j==lo){o++;if(alive[j])reach++,remain.push_back(j);}}cout<<"COLD native "<<(isp?"P6":"Y221")<<" g="<<g<<" extra="<<mode<<" orientations="<<N<<" flagged native sheets="<<spec.size()<<" triple options "<<T[0].size()<<","<<T[1].size()<<","<<T[2].size()<<" labelled fixed centers still possible="<<total-covered<<"/"<<total<<" orbit reps "<<reach<<"/"<<o<<" after "<<nprice<<" prices minimum integer separation "<<mingap<<endl;cout<<"uncovered canonical centers";for(int j:remain)cout<<" "<<j;cout<<endl;if(want>=0)assert(reach==want);}

~~~~~~


<a id="item-85501e9fe681"></a>

### astra_max_plane/seven19_micro_hull.py

~~~~~~py
"""DISCOVERY ONLY: warm joint column-generation restricted to physically real dense extra rows. Entire ambient geometry is intentionally not stored. Every discovered integer vector must be separately subjected to the streamed complete Cramer catalogue before using it as an exclusion."""
from pathlib import Path
import os,sys,subprocess
from seven19_eight_native import setup
from seven19_response_hull import go
def run(parent,g,base,nn):
 parent=Path(parent);g=int(g);nn=int(nn);r=parent/f'micro-{g}-{nn}';r.mkdir(exist_ok=True);setup(r,g,base);f=r/f'{g}.native-in';raw=f.read_text().splitlines();nt,nf=map(int,raw[0].split());idx=1+nf+15;keep=[]
 for l in raw[idx:]:
  _,d,*a=map(int,l.split());v=[0]
  for x in a[:7]:v +=[t+x for t in v]
  if v.count(d)>=nn:keep.append(l)
 ff=r/'dense.in';ff.write_text(f'{len(keep)} {nf}\n'+'\n'.join(raw[1:idx]+keep)+'\n');subprocess.run([parent/'atlas',ff,r/f'{g}.raw'],check=True);s=r/'native.so'
 if not s.exists():s.symlink_to(parent/'native.so')
 snap=parent/f'conservative-{g}';caps=parent/f'conservative-{g}.bounds'
 pres=r/'base';pres.write_bytes(snap.read_bytes());Path(str(pres)+'.caps').write_bytes(caps.read_bytes())
 os.environ.update(SEVEN_RANK_BOUND='11',SEVEN_REQUIRE_MINIMAL='1',SEVEN_TRANSFER_SNAPSHOT=str(pres));go(r,g,0,2)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-a95a929e0058"></a>

### astra_max_plane/seven19_modular_cg.py

~~~~~~py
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

~~~~~~


<a id="item-20ed7dd464b4"></a>

### astra_max_plane/seven19_multi_native_point.py

~~~~~~py
"""Batch conditional original-point duals. A cache of prices and admissible ≥24-hit columns is used only for discovery. Every claimed terminal is separately checked against *all* true real original hyperplanes with the no-symmetry 3+4 native replayer. Handles arbitrary octagon true graph, any number of known rows, and 0/1 nonnegative original demands."""
from pathlib import Path
import sys,os,json,subprocess,numpy as np
from scipy.optimize import linprog
from seven19_full_axis_micro import high,low
from seven19_seed_price_replay import oracle,E,CUT
from seven19_layers import signatures
P=Path(__file__).resolve().parent;U=(1<<64)-1
def go(root,folder,cap=75):
 root=Path(root);out=Path(folder);out.mkdir(exist_ok=True,parents=True);ln=(root/'input').read_text().splitlines();g,L,n,na,*_=map(int,ln[0].split());p=g.bit_count();k=19-p-L;rr=[int(b[0])+(int(b[1])<<64)for l in ln[2:2+n]for b in[l.split()]];A=np.fromfile(root/'x.key','<i4').reshape(-1,k);jobs=np.arange(len(A)) if os.environ.get('EULER_ALL_3D') else np.fromfile(root/'x.keep','<i4');gs=[v for j,v in enumerate(E)if g>>j&1];cuts=[CUT[e]for e in gs];px=sorted(high(24)-set(CUT.values()));lo=np.array([h&U for h in px],dtype='u8');hi=np.array([h>>64 for h in px],dtype='u8');V=np.unpackbits(np.column_stack([lo,hi]).copy().view('u1'),axis=1,bitorder='little')[:,1:];assert V.shape==(len(px),127);group=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i])for i in range(1,5)];shape=low(24);rows=sorted({a for am in signatures().values()for a in am});cache=[];T=out/'pricing-oracle'; 
 if not T.exists():subprocess.run(['c++','-O2','-std=c++17','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',T],check=True)
 Dall=np.fromfile(root/'x.need','i1').reshape(-1,127);ID=np.arange(127); 
 for j0,i in enumerate(jobs):
  i=int(i);dest=out/f'{g}-{i}.json';H=[rr[z]for z in A[i]];D=Dall[i].astype('i4');B=cuts+H;F=oracle(B,gs);valid=np.ones(len(px),dtype=bool)
  if dest.exists():
   o=json.loads(dest.read_text());y=o.get('y')
   if y:cache.append(np.array(y,dtype='i4'))
   continue
  for q in F:valid &= ((lo&np.uint64(q&U))|(hi&np.uint64(q>>64)))!=0
  X=V[valid].astype('i4');ok=False
  def save(y,how):
   dest.write_text(json.dumps(dict(g=g,K=k,i=i,H=list(map(str,H)),y=y.tolist()),separators=(',',':')));print(i,how,'earned',int(D@y),flush=True);cache.append(y)
  for y in cache:
   capY=int(np.max(X@y));per=[np.r_[0,np.cumsum(sorted(y[a],reverse=True),dtype='i8')]for a in group];cop=int(np.max(sum(per[b][shape[:,b]]for b in range(4))));
   if L*max(capY,cop)<int(D@y):save(y,'cached small capacity');ok=True;break
  if ok:continue
  inp=out/'current.in';(out/'at').write_text(str(i))
  with inp.open('w')as f:
   print(127,1,len(F),len(rows),file=f);print(*ID,file=f);print(*range(8),file=f)
   for q in F:print(q&U,q>>64,file=f)
   for row in rows:print(*row,file=f)
  weights=X@D;ids=np.argsort(-weights,kind='stable')[:400];active=X[ids];native=[];best=None 
  for it in range(int(cap)):
   r=linprog(np.r_[-D,L],np.c_[active,-np.ones(len(active))],np.zeros(len(active)),A_eq=[np.r_[np.ones(127),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success
   if r.fun>=-1e-8:print(i,'OPEN finite genuine subsystem fractional',len(active),flush=True);break
   y=np.maximum(0,np.rint(r.x[:127]*200000)).astype('i4');goal=int(D@y);q=X@y
   if max(q)*L>=goal:
    b=np.flatnonzero(q*L>=goal);bt=b[np.argsort(-q[b],kind='stable')[:45]];active=np.vstack([active,X[bt]]);continue
   yy=out/'current.y';ym=out/'current.r';yy.write_text(' '.join(map(str,[L,goal,64,*y]))+'\n');subprocess.run([T,inp,yy,ym],stderr=subprocess.DEVNULL,check=True);rs=[tuple(map(int,l.split()))for l in ym.read_text().splitlines()]
   if not rs:save(y,'all-type exact');ok=True;break
   new=[tuple((a+(b<<64))>>j&1 for j in range(1,128))for v,a,b in rs];active=np.vstack([active,new])
  else:print(i,'discovery budget',flush=True)
 print('aggregate',len(list(out.glob(f'{g}-*.json'))),'covered',len(jobs),'true4D cores',flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-a1a0ec65188e"></a>

### astra_max_plane/seven19_multitype_chain.py

~~~~~~py
"""Materialize the exact native reveal enumerator for arbitrary multi-normal Walsh signatures. At the root the SUM of multiplicities of unordered normals of the same fixed type, not each bin separately, is prescribed. At lower levels bins expand as before. The extra stop/step budgets are never a negative result."""
import sys,subprocess,tempfile
from pathlib import Path
P=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);subprocess.run([sys.executable,P/'seven19_chain_fast.py',dst],check=True);s=dst.read_text();h='algorithm array vector set map numeric iostream fstream cstdint cassert cstdlib cstring tuple climits bitset queue stdexcept string utility';s=s.replace('#include <bits/stdc++.h>','\n'.join('#include <'+v+'>'for v in h.split()))
a=s.index('auto&o=L[0];int m=',s.index('int main('));s=s[:a]+r'''auto&o=L[0];int m=o.b.size(),nc=K+o.P.size();auto score=[&](int a,int k){return k<K?o.b[a].cmax[k]:o.b[a].cqt[k-K];};vector<int>need=ds;need.insert(need.end(),o.de.begin(),o.de.end());vector<int>ids(m);iota(ids.begin(),ids.end(),0);sort(ids.begin(),ids.end(),[&](int a,int b){if(o.b[a].ty!=o.b[b].ty)return o.b[a].ty<o.b[b].ty;return o.b[a].cap<o.b[b].cap;});vector<vector<int>>sc(m+1,vector<int>(nt));for(int i=m-1;i>=0;i--){sc[i]=sc[i+1];auto&b=o.b[ids[i]];sc[i][b.ty]+=b.cap;}
// Per-coordinate, per-type suffix maxima ignore all cross-coordinate consistency. Valid (weak) upper bounds, also if some unordered normals have been removed by legitimate per-column capacity. Prefixes must pay each type exactly once in aggregate.
vector<vector<int>>sm(m+1,vector<int>(nc,-100000));for(int i=m-1;i>=0;i--){int j=ids[i];for(int k=0;k<nc;k++)sm[i][k]=max(score(j,k),i+1<m&&o.b[ids[i+1]].ty==o.b[j].ty?sm[i+1][k]:-100000);}
vector<vector<int>>future(m+1,vector<int>(nc));for(int i=m-1;i>=0;i--){future[i]=future[i+1];if(i+1<m&&o.b[ids[i+1]].ty!=o.b[ids[i]].ty)for(int k=0;k<nc;k++)future[i][k]+=quota[o.b[ids[i+1]].ty]*sm[i+1][k];}vector<int>qr=quota,y(nc);Sel s;auto root=[&](auto&&r,int i,int rem)->void{if(halt||win)return;if(++steps>maxstep){halt=true;return;}if(i==m){if(rem==0){for(int v:qr)assert(v==0);run(0,s);}return;}int j=ids[i];auto&b=o.b[j];int t0=b.ty;if(qr[t0]>sc[i][t0])return;for(int k=0;k<nc;k++)if(y[k]+qr[t0]*sm[i][k]+future[i][k]<need[k])return;int mi=max(0,qr[t0]-sc[i+1][t0]),mx=min({rem,b.cap,qr[t0]});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);for(int k=0;k<nc;k++)y[k]+=z*score(j,k);qr[t0]-=z;r(r,i+1,rem-z);qr[t0]+=z;for(int k=0;k<nc;k++)y[k]-=z*score(j,k);if(z)s.pop_back();if(halt||win)return;}};for(int j=0;j<nt;j++)if(sc[0][j]<quota[j]){cout<<g<<" NO empty or insufficient root type "<<j<<endl;return 0;}root(root,0,h);cout<<g<<" "<<(win?"YES":halt?"OPEN":"NO")<<" rows "<<n<<" groups "<<m<<" native "<<used<<" partial "<<steps<<" levels";for(int i=0;i<8;i++)cout<<" "<<vis[i]<<"/"<<pass[i];cout<<endl;}
''';dst.write_text(s)
s=dst.read_text();a=s.index('int main(int ac,char**av)');b=s.index('setup();auto&o=L[0]',a)
s=s[:a]+r'''int main(int ac,char**av){bool bin=ac>4&&string(av[4])=="bin";ifstream f(av[1],bin?ios::in|ios::binary:ios::in);assert(f);auto integer=[&](){int v;if(bin)f.read((char*)&v,4);else f>>v;return v;};if(getenv("SEVEN_CHAIN_STOP"))stopL=atoi(getenv("SEVEN_CHAIN_STOP"));int n,nt;g=integer();h=integer();n=integer();K=integer();nt=integer();limit=atoll(av[2]);maxstep=ac>3?atoll(av[3]):500000000;for(int&i:ord)i=integer();for(int&i:D)i=integer();ds.resize(K);for(auto&i:ds)i=integer();quota.resize(nt);for(auto&i:quota)i=integer();for(int j=0;j<n;j++){Ato a;u64 lo,hi;a.idx=integer();a.cap=integer();a.type=integer();for(auto&i:a.a)i=integer();if(bin){f.read((char*)&lo,8);f.read((char*)&hi,8);}else f>>lo>>hi;a.bits=(U(hi)<<64)|lo;assert(pc(a.bits)>0);a.w.resize(K);if(bin){vector<int16_t>w(K);f.read((char*)w.data(),2*K);copy(w.begin(),w.end(),a.w.begin());}else for(auto&i:a.w)f>>i;assert(f);A.push_back(move(a));}'''+s[b:];dst.write_text(s)
s=dst.read_text();a='void setup(){int fm=0;';assert a in s;s=s.replace(a,r'''int Btag(Ato const&t){int mode=getenv("SEVEN_NATIVE_BTAG")?atoi(getenv("SEVEN_NATIVE_BTAG")):0;if(!mode)return 0;array<int,8>a;for(int j=0;j<8;j++)a[j]=t.a[j+1];auto so=a;sort(so.begin(),so.end());array<int,8>b{-1,0,0,0,0,1,1,1};if(t.a[0]!=1||so!=b)return 0;int mask=0,z=0,id=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,id++)if((g>>id)&1){if(a[i]*a[j]==-1)mask|=1<<z;z++;}if(mode==1)return __builtin_popcount((unsigned)mask);if(mode==2)return __builtin_popcount((unsigned)(mask&21))+4*__builtin_popcount((unsigned)(mask&10));if(mode==3)return mask;int v=find(a.begin(),a.end(),-1)-a.begin();return (mask?__builtin_popcount((unsigned)mask)+4*(v==ord[0]||v==ord[1]):0);}void setup(){int fm=0;''');s=s.replace('map<array<int,9>,int>mp;','map<pair<int,array<int,9>>,int>mp;');s=s.replace('if(!mp.count(k)){mp[k]=o.b.size();o.b.emplace_back();}int j=mp[k];','auto kk=make_pair(Btag(A[i]),k);if(!mp.count(kk)){mp[kk]=o.b.size();o.b.emplace_back();}int j=mp[kk];');assert 'int j=mp[kk];'in s;dst.write_text(s)

~~~~~~


<a id="item-e8bb60e38b87"></a>

### astra_max_plane/seven19_native_chain.cpp

~~~~~~cpp
// Exact orbit-tower count boxes. Inspired by astra_cube6/ten/chain/chain.cpp.
// Eight augmented labels, 127 folded points, unrestricted signed sheet catalog.
// No symmetry imposed on the completion; exact cap-open is deliberately distinct from NO.
#include <bits/stdc++.h>
using namespace std;using u64=uint64_t;using U=__uint128_t;
int pc(U a){return __builtin_popcountll((u64)a)+__builtin_popcountll((u64)(a>>64));}
int tz(U a){u64 l=a;return l?__builtin_ctzll(l):64+__builtin_ctzll((u64)(a>>64));}
const int M=127;const U full=(U(1)<<127)-1;
struct Ato{array<int,9>a;U bits;int cap,idx,type;vector<int>w;};vector<Ato>A;
struct Bin{vector<int>at,ch;vector<int> cqt,cmax,cmin;U un=0,in=full;int cap=0,ty=-1;};struct Lv{vector<Bin>b;vector<U>P;vector<int>de,md;vector<vector<int>>kid;vector<int>id;};array<Lv,8>L;
array<int,8>ord;array<int,M>D;vector<int>ds,quota;vector<vector<int>>yt;int h,K,g;long long used,limit,steps,maxstep;array<long long,8>pass{},vis{};bool win=false,halt=false;int stopL=-1;using Sel=vector<pair<int,int>>;
int pkey(int i,int fm){int a=i+1,b=255^a,sa=__builtin_popcount(a),sb=8-sa;if(sa>sb)swap(a,b),swap(sa,sb);if(sa==4)return sa*256+min(a&fm,b&fm);return sa*256+(a&fm);}
void setup(){int fm=0;for(int l=0;l<8;l++){auto&o=L[l];map<int,int>pi;for(int i=0;i<M;i++){int k=pkey(i,fm);if(!pi.count(k)){pi[k]=o.P.size();o.P.push_back(0);}o.P[pi[k]]|=U(1)<<i;}for(auto u:o.P){int s=0,m=0;for(;u;u&=u-1){s+=D[tz(u)];m=max(m,D[tz(u)]);}o.de.push_back(s);o.md.push_back(m);}
map<array<int,9>,int>mp;for(int i=0;i<A.size();i++){auto k=A[i].a;for(int j=0;j<8;j++)k[1+j]=A[i].a[1+ord[j]];sort(k.begin()+1+l,k.end());if(!mp.count(k)){mp[k]=o.b.size();o.b.emplace_back();}int j=mp[k];auto&b=o.b[j];o.id.push_back(j);b.at.push_back(i);b.un|=A[i].bits;b.in&=A[i].bits;b.cap=min(h,b.cap+A[i].cap);if(b.ty<0)b.ty=A[i].type;assert(b.ty==A[i].type);}
for(auto&b:o.b){for(U s:o.P){int val=pc(s&A[b.at[0]].bits);for(int i:b.at)assert(pc(s&A[i].bits)==val);b.cqt.push_back(val);}for(int j=0;j<K;j++){int mx=-1000000,mi=1000000;for(int i:b.at){mx=max(mx,A[i].w[j]);mi=min(mi,A[i].w[j]);}b.cmax.push_back(mx);b.cmin.push_back(mi);}}
if(l){auto&pr=L[l-1];for(auto&b:pr.b){set<int>s;for(int i:b.at)s.insert(o.id[i]);b.ch.assign(begin(s),end(s));}for(auto u:pr.P){vector<int>s;for(int i=0;i<o.P.size();i++)if(u&o.P[i]){assert((u&o.P[i])==o.P[i]);s.push_back(i);}assert(s.size()==1||s.size()==2);pr.kid.push_back(s);}}if(l<7)fm|=1<<ord[l];}}
struct Op{vector<int>ns,inc;};map<tuple<int,int,int>,vector<Op>>cache;
vector<Op>&ops(int l,int j,int q){auto key=make_tuple(l,j,q);auto found=cache.find(key);if(found!=cache.end())return found->second;auto&out=cache[key];auto&nx=L[l+1];auto&ch=L[l].b[j].ch;int m=ch.size();vector<int>ns(m);auto f=[&](auto&&f,int i,int n)->void{if(i==m){if(n)return;Op z;z.ns=ns;z.inc.assign(nx.P.size(),0);for(int a=0;a<m;a++)if(ns[a])for(int x=0;x<nx.P.size();x++)z.inc[x]+=ns[a]*nx.b[ch[a]].cqt[x];out.push_back(move(z));return;}int lo=i==m-1?n:0;for(int v=lo;v<=min(n,nx.b[ch[i]].cap);v++){ns[i]=v;f(f,i+1,n-v);}};f(f,0,q);return out;}
void run(int l,const Sel&s){if(win||halt)return;if(++used>limit){halt=true;return;}vis[l]++;auto&o=L[l];int np=o.P.size();vector<int>cm(np);for(auto[j,q]:s){auto&b=o.b[j];if(q>b.cap)return;for(int x=0;x<np;x++)cm[x]+=q*b.cqt[x];}for(int x=0;x<np;x++)if(cm[x]<o.de[x])return;
for(int k=0;k<K;k++){int z=0;for(auto[j,q]:s)z+=q*o.b[j].cmax[k];if(z<ds[k])return;}
if(l>=1){for(int x=0;x<np;x++){int fo=0,av=0;for(auto[j,q]:s){auto&b=o.b[j];if(b.un&o.P[x])av+=q;if((b.in&o.P[x])==o.P[x])fo+=q;}if(av<o.md[x])return;int minc=0;for(U u=o.P[x];u;u&=u-1)minc+=max(D[tz(u)],fo);if(minc>cm[x])return;}}
pass[l]++;if(l==stopL){cout<<"P";for(auto[j,q]:s)cout<<" "<<o.b[j].ty<<":"<<q;cout<<"\n";return;}if(l==7){win=true;cout<<"YES";for(auto[j,q]:s)for(int c=0;c<q;c++)cout<<" "<<A[o.b[j].at.at(0)].idx;cout<<"\n";return;}
auto&nx=L[l+1];vector<int>axis,lo,hi;for(int x=0;x<np;x++)if(o.kid[x].size()==2){int a=o.kid[x][0],b=o.kid[x][1];if(pc(nx.P[a])>pc(nx.P[b]))swap(a,b);axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[x]-nx.de[b]);}
auto ss=s;sort(ss.begin(),ss.end(),[&](auto a,auto b){return ops(l,a.first,a.second).size()<ops(l,b.first,b.second).size();});
int m=ss.size(),n=axis.size();vector<vector<int>>mi(m+1,vector<int>(n)),ma=mi;for(int i=m-1;i>=0;i--){mi[i]=mi[i+1];ma[i]=ma[i+1];auto [j,q]=ss[i];auto&v=ops(l,j,q);if(v.empty())return;for(int x=0;x<n;x++){int a=INT_MAX,b=INT_MIN;for(auto&z:v){int w=z.inc[axis[x]];a=min(a,w);b=max(b,w);}mi[i][x]+=a;ma[i][x]+=b;}}
vector<int>cur(n);Sel sub;auto f=[&](auto&&f,int i)->void{if(halt||win)return;if(++steps>maxstep){halt=true;return;}for(int x=0;x<n;x++)if(cur[x]+mi[i][x]>hi[x]||cur[x]+ma[i][x]<lo[x])return;if(i==m){run(l+1,sub);return;}auto [j,q]=ss[i];auto&ch=o.b[j].ch;for(auto&z:ops(l,j,q)){auto size=sub.size();for(int a=0;a<ch.size();a++)if(z.ns[a])sub.emplace_back(ch[a],z.ns[a]);for(int x=0;x<n;x++)cur[x]+=z.inc[axis[x]];f(f,i+1);sub.resize(size);for(int x=0;x<n;x++)cur[x]-=z.inc[axis[x]];if(halt||win)return;}};f(f,0);}
int main(int ac,char**av){ifstream f(av[1]);assert(f);if(getenv("SEVEN_CHAIN_STOP"))stopL=atoi(getenv("SEVEN_CHAIN_STOP"));int n,nt;f>>g>>h>>n>>K>>nt;limit=atoll(av[2]);maxstep=ac>3?atoll(av[3]):500000000;for(int&i:ord)f>>i;for(int&i:D)f>>i;ds.resize(K);for(auto&i:ds)f>>i;quota.resize(nt);for(int&i:quota)f>>i;for(int j=0;j<n;j++){Ato a;u64 lo,hi;f>>a.idx>>a.cap>>a.type;for(auto&i:a.a)f>>i;f>>lo>>hi;a.bits=(U(hi)<<64)|lo;assert(pc(a.bits)>0);a.w.resize(K);for(int&i:a.w)f>>i;assert(f);A.push_back(move(a));}setup();auto&o=L[0];int m=o.b.size(),nc=K+o.P.size();auto score=[&](int a,int k){return k<K?o.b[a].cmax[k]:o.b[a].cqt[k-K];};vector<int>need=ds;need.insert(need.end(),o.de.begin(),o.de.end());vector<int>ids(m);iota(ids.begin(),ids.end(),0);sort(ids.begin(),ids.end(),[&](int a,int b){bool ua=quota[o.b[a].ty]>=0,ub=quota[o.b[b].ty]>=0;if(ua!=ub)return ua>ub;return o.b[a].cap<o.b[b].cap;});vector<vector<vector<int>>>rmax(m+1,vector<vector<int>>(h+1,vector<int>(nc,-100000000)));for(int k=0;k<nc;k++)rmax[m][0][k]=0;for(int i=m-1;i>=0;i--){auto&b=o.b[ids[i]];int mi=max(0,quota[b.ty]),mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);for(int t=0;t<=h;t++)for(int z=mi;z<=min(mx,t);z++)for(int k=0;k<nc;k++)rmax[i][t][k]=max(rmax[i][t][k],rmax[i+1][t-z][k]+z*score(ids[i],k));}
Sel s;vector<int>y(nc);auto root=[&](auto&&r,int i,int rem)->void{if(halt||win)return;if(++steps>maxstep){halt=true;return;}for(int k=0;k<nc;k++)if(y[k]+rmax[i][rem][k]<need[k])return;if(i==m){if(rem==0)run(0,s);return;}int j=ids[i];auto&b=o.b[j];int mi=max(0,quota[b.ty]),mx=min({rem,b.cap,quota[b.ty]>=0?quota[b.ty]:h});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);for(int k=0;k<nc;k++)y[k]+=z*score(j,k);r(r,i+1,rem-z);for(int k=0;k<nc;k++)y[k]-=z*score(j,k);if(z)s.pop_back();if(halt||win)return;}};root(root,0,h);cout<<g<<" "<<(win?"YES":halt?"OPEN":"NO")<<" rows "<<n<<" groups "<<m<<" native "<<used<<" partial "<<steps<<" levels";for(int i=0;i<8;i++)cout<<" "<<vis[i]<<"/"<<pass[i];cout<<endl;}

~~~~~~


<a id="item-088d0f263e35"></a>

### astra_max_plane/seven19_native_finite_batch.py

~~~~~~py
"""Run a set of independent labelled exact completions; a YES from the raw 127-point tier gives its true oriented equations, OPEN is retained. Symmetry only reorders the search. Bins can comprise more than one original unordered normal per fixed Walsh signature."""
from pathlib import Path
from seven19_packed_chain_input import make
import json,subprocess,sys,tempfile,os,time,re

def run(source,table,exe,od,order,limit,only=None):
 S=Path(source);O=Path(od);O.mkdir(exist_ok=True,parents=True);ids=json.loads((S/'ids').read_text());tests=list(ids)
 if only:tests=json.loads(Path(only).read_text())
 with tempfile.TemporaryDirectory()as t:
  fi=Path(t)/'one.bin'
  for i in tests:
   row=ids.index(i);ans=O/f'{i}.json';ann=0
   if ans.exists()and json.loads(ans.read_text())['st']=='NO':continue
   for d in ('cases','long','last'):
    z=S/d/f'case{row:04d}.json'
    if z.exists()and json.loads(z.read_text())['st']=='NO':ann=1;break
   if ann:continue
   try:make(S/'deep.json',i,order,fi,table,ids=ids,multi=True)
   except (ValueError,AssertionError)as A:print('geometry unresolved',i,type(A).__name__,str(A),flush=True);continue
   v=subprocess.check_output([exe,fi,'40000000',str(limit),'bin'],text=True,env={k:v for k,v in os.environ.items()if k!='SEVEN_CHAIN_STOP'});z=v.splitlines()[-1].split();assert z[1]in ('YES','NO','OPEN');d={'st':z[1],'order':order,'raw':v};ans.write_text(json.dumps(d,separators=(',',':')));print('STRICT NATIVE',i,v.strip(),flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-fafc6d3ceed0"></a>

### astra_max_plane/seven19_native_order_probe.py

~~~~~~py
"""Predict a good reveal ordering for the complete native integer tree. Prefix-only runs are NEVER used as UNSAT certificates."""
from pathlib import Path
import os,itertools,re,subprocess,sys,random
def run(src,exe,i):
 src=Path(src);f=src/f's{i}';base=f.read_text().splitlines();of=src/f'trial-order-{i}';rng=random.Random(9171+int(i));allord=['56743210','05673412','07651423','57463012','17456320','07513462','50263741','75016423'];perm=list(range(8))
 for j in range(45):rng.shuffle(perm);allord.append(''.join(map(str,perm)))
 rr=[]
 for no,order in enumerate(allord):
  buf=base.copy();buf[1]=' '.join(order);of.write_text('\n'.join(buf)+'\n');r=subprocess.check_output([str(exe),str(of),'2000000','7000000'],env={**os.environ,'SEVEN_CHAIN_STOP':'3'},text=True);level=list(map(lambda z:tuple(map(int,z.split('/'))),r.split(' levels')[1].split()));assert 'PREFIX-ONLY'in r
  if 'OPEN'not in r:rr.append((level[3][1],level[3][0],order))
  if no%8==7:print(i,no,sorted(rr)[:3],flush=True)
 rr.sort();print(i,'best',rr[:6],flush=True);best=rr[0][-1];base[1]=' '.join(best);(src/f'best{i}').write_text('\n'.join(base)+'\n')
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-d71049435e7d"></a>

### astra_max_plane/seven19_native_price_spectra.cpp

~~~~~~cpp
// Original labels, fixed primitive signatures: independent exact multi-price bounds before any finite-graph CP search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
using namespace std;using U=uint64_t;using V=array<int,8>;using L=long long;
struct B{U a,b;};struct Sweep{int id,d;V row;};struct Price{array<array<int,256>,16>s{};};
int main(int ac,char**av){ifstream f(av[1]);ofstream o(av[2]);int K,np,na,nf,n;f>>K>>np>>na>>nf>>n;vector<V>aut(na);for(auto&a:aut)for(auto&i:a)f>>i;vector<B>F(nf);for(auto &v:F)f>>v.a>>v.b;vector<Price>y(K);for(auto&z:y){array<int,128>t{};for(int i=1;i<128;i++)f>>t[i];for(int i=0;i<16;i++)for(int m=1;m<256;m++)z.s[i][m]=z.s[i][m&(m-1)]+t[8*i+__builtin_ctz(m)];}
 vector<Sweep>A(n);for(auto&v:A){f>>v.id>>v.d;for(int&i:v.row)f>>i;}vector<vector<int>>R(np,vector<int>(K,-1000000000));long long nn=0,nok=0;
 for(auto&v:A){auto a=v.row;do{bool keep=true;for(auto &p:aut){int j=0;while(j<8&&a[p[j]]==a[j])j++;if(j<8&&a[p[j]]<a[j]){keep=false;break;}}if(!keep)continue;nn++;
 int h[128]{};array<unsigned char,16>mask{};for(int s=1;s<128;s++){h[s]=h[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(h[s]==v.d)mask[s/8]|=1u<<(s%8);}U b1=0,b2=0;for(int i=0;i<8;i++){b1|=U(mask[i])<<(8*i);b2|=U(mask[8+i])<<(8*i);}for(auto p:F)if(!(p.a&b1)&&!(p.b&b2)){keep=false;break;}if(!keep)continue;nok++;
 auto &r=R[v.id];for(int j=0;j<K;j++){const auto&s=y[j].s;int z=0;for(int b=0;b<16;b++)z+=s[b][mask[b]];r[j]=max(r[j],z);}
 }while(next_permutation(a.begin(),a.end()));}for(int i=0;i<np;i++){for(int k:R[i])o<<k<<' ';o<<'\n';}cerr<<"exact projected price native geometry "<<n<<' '<<nn<<' '<<nok<<' '<<K<<endl;}

~~~~~~


<a id="item-51dbfb2d06c2"></a>

### astra_max_plane/seven19_native_price_spectra.py

~~~~~~py
"""Before full graph geometry, bound each four-layer signature by labelled integer weights from any source, on ALL legitimate 7D orientations. Their proposer is not part of the proof. Weights are symmetrized over the graph stabilizer, with a common downward-free integer scale. Filtering an actual solution via any profile is always conservative."""
from itertools import combinations,permutations
from pathlib import Path
import numpy as np,sys,json,subprocess,math
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
P=Path(__file__).resolve().parent
def run(g,b,fs,pr,out,exe):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);G=json.load(open(pr));assert int(G['g'])==g;F=list(combinations(range(8),2));E=[e for j,e in enumerate(F)if g>>j&1];au=[p for p in permutations(range(8))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];per=np.array([[min(w:=sum(1<<p[i]for i in range(8)if s>>i&1),255^w)-1 for s in range(1,128)] for p in au]);N=np.array([[s>>i&1 for i in range(8)]for s in range(1,128)]);req=7-np.array([N[:,i]!=N[:,j]for i,j in E]).sum(axis=0)
 Y=set()
 for y in G['weights']:
  y=np.array(y)[per].sum(axis=0);z=np.gcd.reduce(y);assert z>0;y//=z
  # scale to small bounded integers for overflow-safe, complete fresh source pricing.
  if max(y)>50000:y=np.rint(y*30000./max(y)).astype(int)
  assert min(y)>=0 and max(y)*127<2**30;Y.add(tuple(map(int,y)))
 if G.get('final_integer'):
  W=np.array(G['weights'],dtype=int);assert np.all(W>=0)and W.max()*127<2**30 and sorted(set(map(tuple,W)))==list(map(tuple,W)) and all(np.all(w[per]==w)for w in W)
 else:W=np.array(sorted(Y))
 T=[tuple(map(int,s.split()[:4]))for s in Path(b).read_text().splitlines()];Z=Path(fs).read_text().splitlines();I=[[(i,m)for i,m in (map(int,a.split(':'))for a in k.split('|')[1].split())]for k in Z];H=signatures();ids=sorted({i for k in I for i,m in k});A=[(i,d,*a)for i in ids for d,*a in H[T[i]]];nf=forbidden_fold(g)
 with (out/'in').open('w')as f:
  def row(a):print(*a,file=f)
  row((len(W),len(T),len(au),len(nf),len(A)));[row(p)for p in au];[row((q%(1<<64),q>>64))for q in nf];[row(y)for y in W];[row(a)for a in A]
 subprocess.run([exe,out/'in',out/'max'],check=True);M=np.loadtxt(out/'max',dtype=np.int64);target=W@req;remaining=[];kill={};bounds={}
 for j,prof in enumerate(I):
  v=sum(m*M[i]for i,m in prof);gap=v-target
  if min(gap)<0:kill[j]=int(np.argmin(gap));continue
  remaining.append(j)
  for i,m in prof:
   if i in bounds:bounds[i]=np.minimum(bounds[i],M[i]-gap)
   else:bounds[i]=M[i]-gap
 res=dict(graph=g,ids=remaining,weights=W.tolist(),bounds={i:q.tolist()for i,q in bounds.items()},killed=kill);(out/'proof').write_text(json.dumps(res,separators=(',',':')));(out/'ids').write_text(json.dumps(remaining));(out/'spec').write_text(''.join(Z[i]+'\n'for i in remaining));print('raw integer prices',g,len(W),'valid',len(remaining),'of',len(I),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),*sys.argv[2:])

~~~~~~


<a id="item-b394b56141c1"></a>

### astra_max_plane/seven19_native_sixfold.py

~~~~~~py
"""Lift five-dimensional c=6 raw templates into an unconstrained-orientation seven-dimensional putative 19-sheet cover for a fixed genuine-cut graph. Row capacity checks with all group slots integral. No result about previously discarded low columns without full pack replay."""
from five17_raw_template_library import get0
from seven19_pair_template_graphs import get,F
from seven19_high_quotient_light import Geo
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import numpy as np,sys,os,json
def build(f,x0,price):
 pp=Path(f);g=int(pp.stem[1:]);Ed=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];J=np.load(f);geo=Geo(f);u=geo.up.copy()
 for proof in json.load(open(price))['proof']:
  y=np.zeros(len(geo.D),dtype=np.int64)
  for i,h in proof:y[i]=h
  u=geo.proof(y,u);assert u is not None
 V=J['v'];r=J['req'];Z=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(np.int16);W=J['weights'];mx=(Z@W.T).max(axis=0);sl=geo.t*mx-r@W.T;hs=np.minimum(geo.t,r+np.where(W.T>0,sl//np.maximum(1,W.T),geo.t).min(axis=1));kept=[i for k,a in enumerate(geo.inds)if u[k]for i in a];kk=[k for k,a in enumerate(geo.inds)if u[k]for i in a];a=np.concatenate((Z[kept],-Z[kept],geo.F[:,kk].T),axis=1);d=np.r_[r,-hs,geo.D];
 if os.environ.get('FOLD6_NATIVE_ONLY'):
  kept=list(range(len(V)));a=Z;d=r
 V=V[kept];aut=[p for p in permutations(range(8))if {tuple(sorted((p[i],p[j])))for i,j in Ed}==set(Ed)];L,R=get0();Lid={h:i for i,h in enumerate(L)};dd=get(g);left=set(dd);outs=[]
 while left:
  pair=min(left);o={tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in pair))for p in aut};left-=o;blk,fx,ok=dd[pair]
  fixed=[j for j in range(15)if fx>>j&1];T=R[np.all(np.any(R[:,:,None]==fixed,axis=1),axis=1)];tt=np.array([z[~np.isin(z,fixed)]for z in T],dtype=int).reshape(-1,geo.t);B=np.array([[i in b for b in blk]for i in range(8)],dtype=np.int16);bb=V[:,1:]@B;de=V[:,0];z=np.gcd.reduce(np.c_[de,bb],axis=1);S=[Lid.get(tuple(v),-1)for v in np.c_[de,bb]//z[:,None]];ix=[np.flatnonzero(np.array(S)==j)for j in range(len(L))];n=len(d);U=np.array([a[ii].max(axis=0)if len(ii)else np.full(n,-620,dtype=np.int16)for ii in ix]);T2=[]
  for i in range(0,len(tt),40):
   pa=tt[i:i+40];win=np.sum(U[pa],axis=1,dtype=np.int32);valid=(win>=d).all(axis=1);T2.extend(i+k for k in np.flatnonzero(valid))
  print('g',g,'pair',pair,'orbit',len(o),'all-labelled-raw-template',len(tt),'passes-simultaneous-capacity',len(T2),flush=True);outs.append([pair,len(o),len(tt),len(T2)])
  if T2:np.savez_compressed(str(x0)+'-p'+'_'.join(''.join(map(str,e))for e in pair)+'.npz',a=a,d=d,v=V,labels=S,sel=tt[T2],indices=[int(k)for k in kept],g=g,fx=fx)
 Path(str(x0)+'-summary.json').write_text(json.dumps(outs,separators=(',',':')))
if __name__=='__main__':build(*sys.argv[1:4])

~~~~~~


<a id="item-d9f3da7dc2c9"></a>

### astra_max_plane/seven19_native_terminal.py

~~~~~~py
"""Full native eight-label completion replay for original Walsh ids of a priced tier. Reconstructs real oriented normals from each raw 127-bit trace. Accepts only exhaustive NO (neither resource-limit OPEN nor a stopped prefix), and checks every printed count."""
from pathlib import Path
import re,os,sys,subprocess,json,tempfile
from seven19_packed_chain_input import make
P=Path(__file__).resolve().parent
def replay(geom,tab,ids,records,directory):
 d=Path(directory);cpp=d/'native-chain.cpp';exe=d/'native-chain';subprocess.run([sys.executable,P/'seven19_chain_fast.py',cpp],check=True)
 h='algorithm array vector set map numeric iostream fstream cstdint cassert cstdlib cstring tuple climits bitset queue stdexcept string utility';cpp.write_text(cpp.read_text().replace('#include <bits/stdc++.h>','\n'.join('#include <'+a+'>' for a in h.split())));subprocess.run(['c++','-O1','-std=c++17',cpp,'-o',exe],check=True)
 for si,rec in records.items():
  i=int(si);order,raw,total,partial=rec;assert len(order)==8 and sorted(order)==list('01234567')and total>0 and partial>0;inp=d/f'native{i}';make(geom,i,order,inp,tab,ids=ids)
  env={k:v for k,v in os.environ.items()if k!='SEVEN_CHAIN_STOP'};z=subprocess.check_output([exe,inp,str(total+5),str(partial+5)],text=True,env=env);res=re.fullmatch(r'(\d+) NO rows (\d+) groups (\d+) native (\d+) partial (\d+) levels((?: \d+/\d+){8})\n',z);assert res and int(res[2])==raw and int(res[4])==total and int(res[5])==partial,(i,z,rec);print('PASS eight-label native integer completion, original spectrum',i,z.strip(),flush=True)

~~~~~~


<a id="item-4ad9e8eacf13"></a>

### astra_max_plane/seven19_native_typed.py

~~~~~~py
"""Float-free native p=3 profile preparation. Each graph order simply refines labelled choices, never requires a symmetric solution."""
from pathlib import Path
import sys, numpy as np,subprocess,tempfile,os
from itertools import combinations,product
from seven19_double_fold import merged
from seven_pack_sat import charges
def make(f,z,order=None):
 J=np.load(f);g=int(f.stem[1:]);r=J['req'].astype(int);t=int(J['remainder']);T=J['types'].astype(int);q=J['quota'].astype(int);V=J['v'].astype(int);E=[e for j,e in enumerate(combinations(range(8),2))if g>>j&1];la=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)]);a=np.unpackbits(J['bits'],axis=1,bitorder='little')[:,1:].astype(int);U=np.full(len(T),t);W=[];rhs=[];Q=V;cc=[]
 for x,c in zip(a.T,r):W.append(x);rhs.append(c)
 for x,c,e in zip(a.T,r,J['excess'][la-1]):W.append(-x);rhs.append(-int(c+e))
 for e in E:
  i,k=e;vs=np.c_[Q[:,[j+1 for j in range(8)if j not in e]],Q[:,i+1]+Q[:,k+1]];v=np.sort(vs,axis=1);cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
 for e,f0 in combinations(E,2):
  vs=np.stack([Q[:,np.array(b)+1].sum(axis=1)for b in merged(e,f0)],axis=1);v=np.sort(vs,axis=1);cc.append((np.all(v[:,:-2]==0,axis=1)&np.all(v[:,-2:]==Q[:,0:1],axis=1)).astype(int))
 H=np.stack(cc);target=np.array([7-len(E)]*len(E)+[8-len(E)]*(len(cc)-len(E)));W+=cc;rhs+=target.tolist()
 C=np.array([charges(tuple(v),sorted(E))for v in V]);U[np.max(C,axis=1)==2]=0
 for x in C.T:W.append(-(x>0).astype(int));rhs.append(-2)
 for i,c in enumerate(q):W.append((T==i).astype(int));rhs.append(c);W.append(-(T==i).astype(int));rhs.append(-c)
 tt=np.stack(list(product(range(3),repeat=len(target))));P=np.vstack([tt@H,W]);d=np.r_[tt@target,rhs];G=[T==i for i in range(len(q))];uf=U>0
 for it in range(4):
  if any(not np.any(uf&on)for on in G):return False
  mt=np.stack([P[:,uf&on].max(axis=1)for on in G],axis=1);budget=mt@q-d
  if min(budget)<0:return False
  for i in range(len(P)):
   df=mt[i,T]-P[i];U=np.minimum(U,np.where(df>0,budget[i]//np.maximum(1,df),t))
  if np.array_equal(uf,U>0):break
  uf=U>0
 il=np.flatnonzero(U);w=np.stack(W);dem=np.array(rhs);minima=w[:,il].min(axis=1);w=w-minima[:,None];dem=dem-t*minima;ok=dem>0;w=w[ok];dem=dem[ok]
 # The C++ grouping may have several coefficient orbits with a common three-layer signature. Keep the summed quota equations above when so.
 quant=q.copy()
 for i in range(len(q)):
  if len({(int(v[0]),*sorted(v[1:]))for v in V[uf&(T==i)]})>1:quant[i]=-1
 if order is None:
  ds=[sum(i in e for e in E)for i in range(8)];order=[int(np.argmax(ds))]
  while len(order)<8:
   rem=[i for i in range(8)if i not in order];order.append(max(rem,key=lambda i:(sum(tuple(sorted((i,k)))in E for k in order[:2]),sum(tuple(sorted((i,k)))in E for k in order),ds[i])))
 cols=J['bits'].view('<u8').reshape(-1,2)
 with z.open('w')as out:
  print(g,t,len(il),len(w),len(q),file=out);print(*order,file=out);print(*r,file=out);print(*dem,file=out);print(*quant,file=out)
  for i in il:
   lo,hi=map(int,cols[i]);v=(lo+(hi<<64))>>1
   print(i,min(int(q[T[i]]),U[i]),T[i],*V[i],v%(1<<64),v>>64,*w[:,i],file=out)
 return True
if __name__=='__main__':
 src,outd=map(Path,sys.argv[1:3]);outd.mkdir(exist_ok=True,parents=True);g=sys.argv[3];cap=sys.argv[4];sf=sys.argv[5]if len(sys.argv)>5 else None
 for f in sorted(src.glob('type*/g'+g+'.npz'),key=lambda p:p.stat().st_size):
  ff=outd/(f.parent.name+'.log')
  if ff.exists()or(sf and f.parent.name not in sf.split(',')):continue
  with tempfile.TemporaryDirectory(dir='/tmp')as td:
   z=Path(td)/'x';res=make(f,z);ms='NO quota and joint restrictions\n'
   if res:ms=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chainfast'),z,'100000000',cap],check=True,capture_output=True,text=True).stdout
   ff.write_text(ms);print(f.parent.name,ms.strip(),flush=True)

~~~~~~


<a id="item-82078ac30f9d"></a>

### astra_max_plane/seven19_neighbors_replay.py

~~~~~~py
"""Cold all-real radius-k local geometry: check the full S7 orbit and the unconstrained extension-space search, plus piecewise actual witnesses as needed."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import json,sys,subprocess
P=Path(__file__).resolve().parent;J=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];v=[(1,*r['a'],2-sum(r['a']))for r in J];origin=Counter(v)
def main(w,k):
 w=Path(w);w.mkdir(parents=True,exist_ok=True);exe=w/'tree';subprocess.run(['c++','-std=c++17','-O3',P/'seven19_real_localspace.cpp','-o',exe],check=True);(w/'base').write_text('\n'.join(' '.join(map(str,r[1:]))for r in v));com=list(combinations(range(18),k));(w/'jobs').write_text('\n'.join(' '.join(map(str,t))for t in com))
 runargs=[(0,0)] if k<=4 else [(80000,0),(600000,9392),(3000000,4510)];got=set();left=com;ns=[]
 for j,(cap,seed) in enumerate(runargs):
  if not left:break
  (w/'jobs').write_text('\n'.join(' '.join(map(str,t))for t in left));ap=w/f'answers{j}';lp=w/f'log{j}'
  with ap.open('w')as a,lp.open('w')as b:subprocess.run([exe,P.parent/'astra_cube6/small/classes.txt',w/'base',w/'jobs',str(k),str(cap)]+([str(seed)]if seed else []),stdout=a,stderr=b,check=True)
  ls=lp.read_text().splitlines();assert len(ls)==len(left)+1 and all((('status OPEN'in l)^('status complete'in l)) for l in ls[:-1])
  left=[tuple(map(int,l.split()[1:1+k]))for l in ls[:-1]if 'status OPEN'in l];ns.append(ls[-1]);print('pass',j,'open',len(left),ls[-1],flush=True)
  for l in ap.read_text().splitlines():
   u=tuple(map(int,l.split()));assert len(u)==144;got.add(tuple(sorted(u[i:i+8]for i in range(0,144,8))))
 assert not left
 full={tuple(sorted((r[0],)+tuple(r[1+i]for i in p)for r in v))for p in permutations(range(7))};assert len(full)==2520;theory={a for a in full if 18-sum((Counter(a)&origin).values())<=k};print(ls[-1],len(theory),'in known orbit',len(got-theory),'new',flush=True)
 assert got==theory and ((k not in(2,3,4,5))or len(got)=={2:1,3:2,4:5,5:7}[k])
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]))

~~~~~~


<a id="item-ab7cac203158"></a>

### astra_max_plane/seven19_octa_sections.cpp

~~~~~~cpp
// All complete maximal proper hyperplane sections of O_3 x cube_3 (48 marked points), modulo signed permutations independently on both 3-coordinates. No graph or price data.
#include <array>
#include <set>
#include <vector>
#include <numeric>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <cassert>
using namespace std;using V=array<int,7>;using B=array<V,7>;vector<V> X;set<V>P;long long bases=0;
bool add(B&b,V v){for(int j=0;j<7;j++)if(v[j]){if(!b[j][j]){if(v[j]<0)for(int&k:v)k=-k;b[j]=v;return true;}int a=b[j][j],c=v[j],u=0;for(int i=j;i<7;i++){v[i]=a*v[i]-c*b[j][i];u=gcd(u,abs(v[i]));}if(u)for(int i=j;i<7;i++)v[i]/=u;}return false;}
void go(B b,int at,int k){if(k==6){bases++;V n{};for(int i=6;i>=0;i--){if(!b[i][i]){n[i]=1;continue;}int c=0;for(int j=i+1;j<7;j++)c+=b[i][j]*n[j];int h=gcd(abs(c),b[i][i]);for(int j=i+1;j<7;j++)n[j]*=b[i][i]/h;n[i]=-c/h;}int d=0;for(int&i:n)d=gcd(d,i=abs(i));for(int&i:n)i/=d;sort(n.begin()+1,n.begin()+4);sort(n.begin()+4,n.end());P.insert(n);return;}
 for(int j=at;j+6-k<=48;j++){B w=b;if(add(w,X[j]))go(w,j+1,k+1);}}
int main(){for(int j=0;j<3;j++)for(int h:{1,-1})for(int x=0;x<8;x++){V v{};v[0]=1;v[j+1]=h;for(int i=0;i<3;i++)v[4+i]=x>>i&1?1:-1;X.push_back(v);}B b{};assert(add(b,X[0]));go(b,1,1);for(V n:P){for(int i:n)cout<<i<<" ";cout<<"\n";}cerr<<bases<<" anchored rank6 bases -> "<<P.size()<<" section orbits"<<endl;}

~~~~~~


<a id="item-8423610b68d2"></a>

### astra_max_plane/seven19_orbit_integer.py

~~~~~~py
"""Exact certificate-producing small orbit count brancher. Highs only suggests nonnegative prices or a branching variable. Every negative node is certified against integer group maxima or an exhausted integral split; a numerical status alone is never NO."""
import numpy as np,json,sys,time,os
from pathlib import Path
from scipy.sparse import csc_matrix,hstack,vstack
from scipy.optimize._highspy import _core as hp
def solve(J,k,deadline):
 groups=J['options'];e,pr=J['profiles'][k];D=np.array(J['target'],dtype=int);p=len(J['layers']);q=np.array([n for i,n in pr]);os0=[np.asarray(groups[str(i)],dtype=np.int8)for i,n in pr]
 if any(not v.size for v in os0):return dict(st='NO',tree=['empty'])
 a=np.concatenate(os0,axis=0);X=np.c_[a,-a[:,:p]].T;d=np.r_[D,-D[:p]-np.array(e)[J['layers']]];m,n=X.shape;gg=np.concatenate([np.full(len(z),j,dtype=int)for j,z in enumerate(os0)]);vv=[np.flatnonzero(gg==j)for j in range(len(q))];hi=q[gg].copy()
 # exact per-type capacity coordinate pruning, including arbitrary integer upper caps on one choice
 for it in range(3):
  if any(not np.any(hi[ids])for ids in vv):return dict(st='NO',tree=['coord'])
  A=np.stack([X[:,ids[hi[ids]>0]].max(axis=1)for ids in vv],axis=1);b=A@q-d
  if min(b)<0:return dict(st='NO',tree=['coord'])
  H=hi.copy()
  for mt,row,ct in zip(A,X,b):
   fee=mt[gg].astype(np.int16)-row;hi=np.minimum(hi,np.where(fee>0,ct//np.maximum(fee,1),100))
  if np.array_equal(hi,H):break
 si=np.flatnonzero(hi);X=X[:,si];gg=gg[si];hi=hi[si];n=len(si);vv=[np.flatnonzero(gg==j)for j in range(len(q))]
 if any(hi[r].sum()<b for r,b in zip(vv,q)):return dict(st='NO',tree=['coord'])
 # Ignore constraints satisfied by the weakest row in every fixed multiplicity group. For repeated remaining inequalities normalized by per-group constants, keep only the strongest lower bound. Full dual indices are recovered below, so public replay remains unchanged.
 mn=np.stack([X[:,ids].min(axis=1)for ids in vv],axis=1);le=[];best={}
 for r in np.flatnonzero(mn@q<d):
  k0=(X[r].astype(np.int16)-mn[r,gg]).tobytes();rhs=int(d[r]-mn[r]@q);u=best.get(k0)
  if u is None or rhs>u[0]:best[k0]=(rhs,int(r))
 le=sorted(j for _,j in best.values());del best
 if not le:le=[0]
 nr=len(le);F=csc_matrix((np.ones(n,dtype=np.float64),(gg,np.arange(n))),shape=(len(q),n));B=hstack([vstack([csc_matrix(X[le],dtype=np.float64),F],format='csc'),csc_matrix(np.r_[np.ones(nr),np.zeros(len(q))][:,None])],format='csc');s=hp._Highs();s.setOptionValue('output_flag',False);s.setOptionValue('threads',1);s.setOptionValue('solver','simplex');s.setOptionValue('presolve','off');lp=hp.HighsLp();lp.num_col_=n+1;lp.num_row_=nr+len(q);lp.col_cost_=np.r_[np.zeros(n),1.];lp.col_lower_=np.zeros(n+1);lp.col_upper_=np.r_[hi,np.inf];lp.row_lower_=np.r_[d[le],q];lp.row_upper_=np.r_[np.full(nr,np.inf),q];lp.a_matrix_.format_=hp.MatrixFormat.kColwise;lp.a_matrix_.start_=B.indptr;lp.a_matrix_.index_=B.indices;lp.a_matrix_.value_=B.data;s.passModel(lp);lo=np.zeros(n,dtype=int);nodes=0;yes=None
 def price(y,lv,hv):
  z=int(d@y);w=X.T@y;v=int(w@lv);rest=hv-lv
  for j,ids in enumerate(vv):
   r=int(q[j]-sum(lv[ids]));od=ids[np.argsort(-w[ids])];uu=rest[od];take=np.minimum(uu,np.maximum(0,r-np.cumsum(uu)+uu));v+=int(take@w[od])
  return v<z
 def run():
  nonlocal nodes,yes
  nodes+=1
  if time.monotonic()>=deadline:return None
  if any(sum(lo[r])>q[j]or sum(hi[r])<q[j]for j,r in enumerate(vv)):return ['sum']
  s.run()
  if s.getModelStatus()!=hp.HighsModelStatus.kOptimal:return None
  r=s.getSolution();x=np.array(r.col_value);ys=np.zeros(m,dtype=float);ys[le]=np.array(r.row_dual)[:nr]
  if x[-1]>1e-7:
   for fac in (1000,1000000,100000000):
    y=np.maximum(0,np.rint(ys*fac)).astype(np.int64)
    if price(y,lo,hi):return ['p',[[int(i),int(y[i])]for i in np.flatnonzero(y)]]
   return None
  x=x[:-1];z=np.rint(x).astype(int);fr=np.abs(x-z)
  if fr.max()<1e-6:
   assert np.all(lo<=z)and np.all(z<=hi)and min(X@z-d)>=0 and np.array_equal(np.bincount(gg,weights=z,minlength=len(q)),q);yes=[[int(si[i]),int(z[i])]for i in np.flatnonzero(z)];return ['yes']
  # Fractional / low-cap variable. Both branches exhaustive; restore the parent bounds before returning.
  sc=fr/(1+0.15*(hi-lo));j=int(np.argmax(sc));a=int(np.floor(x[j]));oldhi=int(hi[j]);oldlo=int(lo[j]);hi[j]=a;s.changeColBounds(j,float(lo[j]),float(hi[j]));h=run();hi[j]=oldhi;s.changeColBounds(j,float(lo[j]),float(hi[j]))
  if yes is not None:return ['yes']
  if h is None:return None
  lo[j]=a+1;s.changeColBounds(j,float(lo[j]),float(hi[j]));v=run();lo[j]=oldlo;s.changeColBounds(j,float(lo[j]),float(hi[j]))
  if yes is not None:return ['yes']
  if v is None:return None
  return ['s',int(si[j]),a,h,v]
 tree=run();return dict(st='yes'or 'open',tree=tree)if False else dict(st='yes'if yes is not None else 'NO' if tree is not None else'open',nodes=nodes,wit=yes,tree=tree if yes is None else None)
if __name__=='__main__':
 J=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True);sec=float(sys.argv[3]);R=range(len(J['profiles'])) if len(sys.argv)<5 else range(*map(int,sys.argv[4:6]))
 for k in R:
  f=out/f'case{k:04d}.json'
  if f.exists():continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));print(k,z['st'],z.get('nodes',0),flush=True)

~~~~~~


<a id="item-ada7182a3e17"></a>

### astra_max_plane/seven19_orbit_proof.py

~~~~~~py
"""Read strict rational/integer prices and case-splits without invoking any LP. Includes self-calibrated coordinate preprocessing and exact per-type max knapsacks."""
from pathlib import Path
from collections import Counter
from itertools import chain
import numpy as np,sys,json,gzip,os
def test(J,k,tree):
 O=J['options'];e,pr=J['profiles'][k];d=np.array(J['target'],dtype='int64');p=len(J['layers']);quota=np.array([z for _,z in pr],dtype='int64');short=[O[str(i)]for i,n in pr]
 if tree[0]=='p' and all(len(v)for v in short):
  w=np.zeros(len(d)+p,dtype='int64');ss=tree[1];assert len({i for i,v in ss})==len(ss)and all(0<=i<len(w)and v>=0 for i,v in ss)
  for i,v in ss:w[i]=v
  dd=np.r_[d,-d[:p]-np.array(e)[J['layers']]];assert sum(map(int,w))*max(200,int(np.abs(dd).max()))*(1+sum(map(int,quota)))<2**61
  vv=w[:len(d)].copy();vv[:p]-=w[len(d):]
  if sum(int(n)*int((np.asarray(a,dtype='int64')@vv).max())for n,a in zip(quota,short))<int(dd@w):return 1
 opts=[np.array(a,dtype='int64')for a in short]
 if any(not x.size for x in opts):assert tree==['empty'];return 1
 W=np.concatenate(opts);V=np.concatenate([np.full(len(oo),j)for j,oo in enumerate(opts)]);X=np.r_[W.T,-W[:,:p].T];D=np.r_[d,-d[:p]-np.array(e)[J['layers']]];U=quota[V];sets=[np.where(V==j)[0]for j in range(len(quota))];L=np.zeros(len(V),dtype='int64')
 if tree[0]=='p':
  # Price obtained from a different signature profile can close this one already before individual upper pruning. This makes the pooled certificates independently checkable even when this profile also has a one-coordinate obstruction.
  w=np.zeros(len(D),dtype='int64');ss=tree[1];assert len({i for i,v in ss})==len(ss)and all(0<=i<len(w)and v>=0 for i,v in ss)
  for i,v in ss:w[i]=v
  assert sum(map(int,w))*max(int(np.abs(X).max()),int(np.abs(D).max()),1)*(1+sum(map(int,quota)))<2**61
  vv=w@X
  if sum(int(n)*int(vv[ii].max())for n,ii in zip(quota,sets)) < int(D@w):return 1
 # Recompute the same three valid rounds (not the floating search engine).
 for t in range(3):
  if any(not np.any(U[ii])for ii in sets):assert tree==['coord'];return 1
  mx=np.stack([X[:,ii[U[ii]>0]].max(axis=1)for ii in sets],axis=1);gap=mx@quota-D
  if min(gap)<0:assert tree==['coord'];return 1
  old=U.copy()
  for a,v,b in zip(mx,X,gap):
   loss=a[V]-v;sel=loss>0;U[sel]=np.minimum(U[sel],b//loss[sel])
  if np.array_equal(old,U):break
 if any(U[ii].sum()<q for ii,q in zip(sets,quota)):assert tree==['coord'];return 1
 xlim=max(int(np.abs(X).max()),int(np.abs(D).max()),1)*(1+sum(map(int,quota)))
 def go(tr):
  if tr[0]=='sum':assert any(sum(U[ii])<q or sum(L[ii])>q for ii,q in zip(sets,quota));return 1
  if tr[0]=='s':
   j,a=tr[1:3];assert L[j]<=a<U[j];ll,hh=L[j],U[j];U[j]=a;u=go(tr[3]);U[j]=hh;L[j]=a+1;v=go(tr[4]);L[j]=ll;return u+v+1
  assert tr[0]=='p';w=np.zeros(len(D),dtype='int64');assert all(0<=i<len(w)and v>=0 for i,v in tr[1])and len({i for i,v in tr[1]})==len(tr[1])
  for i,v in tr[1]:w[i]=v
  # Worst dimensions and all integer sums stay far below int64. Group knapsack can combine REAL labels only more permissively than the geometry.
  Wlim=sum(map(int,w))*xlim;assert Wlim<2**61
  nz=np.flatnonzero(w);val=w[nz]@X[nz];mx=int(val@L)
  for b,ii in zip(quota,sets):
   rest=int(b-L[ii].sum());assert 0<=rest<=int((U[ii]-L[ii]).sum());sg=ii[np.argsort(-val[ii])];vv=val[sg];cap=U[sg]-L[sg]
   for price,sz in zip(vv,cap):
    h=min(rest,int(sz));mx+=h*int(price);rest-=h
    if not rest:break
  assert mx <int(D@w);return 1
 return go(tree)
def pack(J,ds,dst,skip=False):
 T={};st=Counter()
 for k in range(len(J['profiles'])):
  f=Path(ds)/f'case{k:04d}.json'
  if f.exists():
   z=json.loads(f.read_text());st[z['st']]+=1
   if z['st']=='NO':T[k]=z['tree']
 if not skip:assert len(T)==len(J['profiles'])
 with gzip.open(dst,'wt')as fd:json.dump(T,fd,separators=(',',':'))
 return st
def audit(j,t):
 from seven19_bulk_orbit_prices import get
 J=get(j);T=json.load(gzip.open(t,'rt'));n=0
 for k,tr in T.items():n+=test(J,int(k),tr)
 print('verified graph',J['graph'],'exact strata',len(T),'of',len(J['profiles']),'proof nodes',n,flush=True);return len(T)
if __name__=='__main__':
 if sys.argv[1]=='store':
  from seven19_bulk_orbit_prices import get
  print(pack(get(sys.argv[2]),*sys.argv[3:6]))
 else:audit(sys.argv[1],sys.argv[2])

~~~~~~


<a id="item-43b8ed900245"></a>

### astra_max_plane/seven19_p3_packs.py

~~~~~~py
"""Disjoint fixed-type branches for p=3 after exact fourth-, sixth-, eighth-order Walsh filters. Includes all native real rows of each selected signature and direct folded necessary conditions; nonnegative weights are for pricing only."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
import numpy as np,sys
from seven19_layers import signatures,W,N as Ns
from seven19_graph_transfer import forbidden_fold
from seven19_double_fold import c5
P=Path(__file__).parent;E=list(combinations(range(8),2));X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);ly=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)])-1
def make(g,tbl,pf,folder):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tbl).read_text().splitlines()];folds=forbidden_fold(g);ed=[e for i,e in enumerate(E)if g>>i&1];t=19-len(ed);r=np.maximum(0,7-sum(X[:,i]+X[:,j]==1 for i,j in ed));y=np.array(W,dtype=np.int64)[ly]
 @cache
 def cols(n):
  S=[]
  for v in H[I[n]]:
   d,*a=v
   for u in set(permutations(a)):
    h=X@u==d;m=sum(1<<s for s,x in enumerate(h,1)if x)
    if not all(m&z for z in folds):continue
    c=c5((d,*u),ed)
    if 2 in c:continue
    S.append(((d,*u),np.packbits(np.r_[False,h],bitorder='little'),c))
  return sorted(S,key=lambda w:w[0])
 out=Path(folder);out.mkdir(exist_ok=True,parents=True)
 for j,line in enumerate(Path(pf).read_text().splitlines()):
  a,b=line.split('|');C=[tuple(map(int,s.split(':')))for s in b.split()];quota=[c for i,c in C];V=[];B=[];typ=[];force=[]
  for k,(i,c) in enumerate(C):
   for v,h,fc in cols(i):V.append(v);B.append(h);typ.append(k);force.append(fc)
  if set(typ)!=set(range(len(C))):print(g,j,'emptytype',flush=True);continue
  # Use graph name in output path but profile has own folder.
  sg=out/f'type{j:02d}';sg.mkdir(exist_ok=True);np.savez_compressed(sg/f'g{g}.npz',v=np.array(V,dtype='int16'),bits=np.array(B,dtype=np.uint8),weights=y.reshape(1,-1),remainder=t,req=r,complete=True,types=np.array(typ,dtype=np.uint8),quota=np.array(quota),excess=np.array(list(map(int,a.split()))),force5=np.array(force,dtype=np.int8))
 print('ready',g,flush=True)
if __name__=='__main__':make(int(sys.argv[1]),*sys.argv[2:])

~~~~~~


<a id="item-1afa19455afd"></a>

### astra_max_plane/seven19_p5_special.py

~~~~~~py
"""Combine 6413 ordinary exact prices with the *same* missing raw profile 409 after marking labels 0,2,4,5 so all 127 native points are exposed individually. Store, or replay both levels from their regenerated data. Other mark counts independently agree."""
from pathlib import Path
import sys,json,gzip
from seven19_fast_cert_audit import run,get,pack
D=Path(__file__).resolve().parent/'certificate_examples';G=218103940
def main(j,j2,src=None,src2=None):
 a=D/f'seven19_p5_g{G}.json.gz';b=D/f'seven19_p5_g{G}_409_native.json.gz';J=get(j);J2=get(j2);assert len(J['profiles'])==6414 and J2['profiles']==[J['profiles'][409]]and J2['autos']==1 and len(J2['point_groups'])==127
 if src:
  pack(J,src,a,True);pack(J2,src2,b)
 run(j,a,[409]);run(j2,b)
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-9d853a7a7076"></a>

### astra_max_plane/seven19_p6_complete_replay.py

~~~~~~py
"""Cold replay of the seven-dimensional path obstruction; physical normalized native directions may be reused as an optional speed-up. Default regenerates them from original 7D Cramer catalogue and 6,414 admissible frequency profiles. Does not use any discovery LP or intermediate results. Large temporary atlas kept only once. Upper bound 12 on the 4D quotient is a previously proved input; its standalone cold checker is explicitly linked in the proof."""
from pathlib import Path
import numpy as np,subprocess,sys,os
from seven19_backbone_input_cold import prepare
P=Path(__file__).resolve().parent;C=P/'certificate_examples';cent=[292,378,379,693,698,699,726,774,791,792]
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
  original(r,[]);tab=r/'walsh-q';sp=r/'p5spectra';oi=r/'orient.in';setup('P',tab,sp,oi);atlas=r/'P.atlas';cm([exe('orient','seven19_fourteen_geometry.cpp'),oi,atlas])
 else:atlas=Path(reuse).resolve()
 c4=r/'four-catalog';cm([sys.executable,P/'four16_highcut_catalog.py',c4]);cat=c4/'catalog';model=r/'internal';model.mkdir(exist_ok=True);assert not list(model.glob('live*.npy'))
 first=exe('native','seven19_matching_verify.cpp');raw=cm([first,atlas,C/'seven19_P6_backbone164.txt'],'first.log');assert 'minimum integer separation 64'in raw and 'uncovered canonical centers '+' '.join(map(str,cent))in raw
 prepare('P',atlas,cat,model,12);out=cm([exe('three-local','seven19_backbone_local.cpp'),model,*cent],'three.log');assert out.count('counted 942841')==10 and sum(len(np.fromfile(model/f'local{j}.i32','<i4'))for j in cent)==19009
 cm([sys.executable,P/'seven19_fourfold_local.py',model]);out=cm([exe('four-local','seven19_fourfold_local.cpp'),model,'local',*cent],'four.log');expected=[10,0,2,0,2,6,0,3,6,1];Q=[]
 for j,n in zip(cent,expected):
  ls=np.fromfile(model/f'local4raw_{j}.i32',dtype='<i4');assert len(ls)==n;Q.extend((j,int(i)//971,int(i)%971)for i in ls)
 ep=r/'all-endpoints';ep.write_text(''.join('%d %d %d\n'%q for q in sorted(Q)));assert ep.read_bytes()==(C/'seven19_P6_terminal30.txt').read_bytes();cm([exe('independent-four','seven19_fourfold_independent.cpp'),model,*cent],'independent-four.log');out=cm([first,atlas,C/'seven19_P6_terminal25.txt',ep],'terminal.log');assert '30 of 30'in out and 'gap 1834'in out
 print('PASS: with P6 plus two isolated augmented labels as its entire true-cut graph, a seven-dimensional 19-plane 7-cover is impossible.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-463dfa2a2129"></a>

### astra_max_plane/seven19_packed_chain_input.py

~~~~~~py
"""Use the independently verified native orientation atlas of a profile in the *different* exact label-reveal tree of seven19_native_chain.cpp. Folding coordinates, original point bits and each retained upper bound are exact. A cap-open log is never taken as a theorem."""
from pathlib import Path
import numpy as np,sys,json,os
from itertools import permutations,combinations
from seven19_modular_cg import MCG
from seven19_bulk_orbit_prices import get
from seven19_layers import signatures
from functools import cache,lru_cache
@cache
def phase_data(tab):return signatures(),[tuple(map(int,s.split()[:4]))for s in Path(tab).read_text().splitlines()],np.array([[(s>>j)&1 for j in range(8)]for s in range(1,128)],dtype=np.int16)
@cache
def words(mult):return np.array(sorted(set(permutations(tuple(i for i,m in enumerate(mult)for j in range(m))))),dtype=np.int8)
@lru_cache(maxsize=9)
def contains(i,tab,keep=None):
 A,rows,x=phase_data(tab);d0={};ngeom=0;allow=None if keep is None else set(keep)
 for d,*v in A[rows[i]]:
  types=sorted(set(v));a=np.array(types,dtype=np.int16)[words(tuple(v.count(t)for t in types))];p=np.packbits(a@x.T==d,axis=1,bitorder='little')
  for b,t in zip(p,a):
   k=b.tobytes()
   if allow is not None and k not in allow:continue
   assert k not in d0;d0[k]=(d,*map(int,t))
 return d0
def make(j,ii,order,out,tab,mcut=None,ids=None,multi=False):
 J=get(j);k=(ids if ids is not None else json.loads((Path(j).parent/'ids').read_text())).index(ii);M=MCG(J,k);assert len(J['layers'])==127
 if mcut:
  for tr in json.load(open(mcut)):assert M.add(tr)
 A,d=M.mat();
 if os.environ.get('SEVEN_MARKED_FOUR_CATALOG'):
  from seven19_fourcut_prices import targets
  cf,cd=targets(J,k,os.environ['SEVEN_MARKED_FOUR_CATALOG']);A=np.r_[A,cf];d=np.r_[d,cd];
 if os.environ.get('SEVEN_ALL_FOUR_GAIN'):
  from seven19_four_frontier_features import constraints
  ct,cd=constraints(J,k,int(os.environ['SEVEN_ALL_FOUR_GAIN']));A=np.r_[A,ct];d=np.r_[d,cd];
  # Repeat exact grouped marginal caps with the stronger projection rows. Negative upper room is already a certificate, not merely cap-open.
  for _ in range(3):
   if any(not np.any(M.U[idx])for idx in M.gg0):raise ValueError('certified joint 4D quotient capacity failure')
   mx=np.stack([A[:,idx[M.U[idx]>0]].max(axis=1)for idx in M.gg0],axis=1);room=mx@M.Q-d
   if min(room)<0:raise ValueError('certified joint 4D quotient capacity failure')
   old=M.U.copy()
   for mr,co,rem in zip(mx,A,room):
    z=mr[M.gg]-co;M.U=np.minimum(M.U,np.where(z>0,rem//np.maximum(1,z),200))
   if np.array_equal(old,M.U):break
 W=np.concatenate([J['options'][str(i)]for i,n in M.pr]);cap=M.U;B=cov=W[:,:127];bs=np.packbits(B,axis=1,bitorder='little');R=[];sizes=[];allowed=cap>0
 for g,(idx,qt)in enumerate(M.pr):
  hh=tuple(sorted(set(b.tobytes()for b in bs[M.sl[g]:M.sl[g+1]])))if multi else None;hd=contains(idx,tab,hh);sizes.append((idx,qt,len(hd)))
  if not multi:assert len({(r[0],*sorted(r[1:]))for r in hd.values()})==1,'fixed type quota requires one unordered normal'
  for c in range(M.sl[g],M.sl[g+1]):R.append(hd[bs[c].tobytes()])
 # Optional nonredundant joint prices: constant shifts per type eliminate all rows that are automatically satisfied. Negative entries and large scales are not needed in this profile.
 sub=A[:,allowed];gg=M.gg[allowed];q=M.Q;sets=[np.where(gg==j)[0]for j in range(len(q))];Z={};mm=np.stack([sub[:,sv].min(axis=1)for sv in sets],axis=1)
 for j in range(len(d)):
  r=int(d[j]-mm[j]@q)
  if r<=0:continue
  w=sub[j].astype(np.int16)-mm[j,gg];dv=int(np.gcd.reduce(w));assert dv>0;r=(r+dv-1)//dv;w=np.minimum(w//dv,r);t=w.tobytes();Z[t]=max(r,Z.get(t,0))
 K=[np.frombuffer(v,dtype=np.int16)for v in Z];targets=list(Z.values());DS=np.array(J['target'][:127]);rids=np.where(allowed)[0]
 if str(out).endswith('.bin'):
  dt=np.dtype([('data','<i4',(12,)),('mask','<u8',(2,)),('W','<i2',(len(K),))]);V=np.empty(len(rids),dtype=dt);V['data']=np.c_[rids,cap[rids],gg,np.array(R)[rids]];V['mask']=bs[rids].copy().view('<u8');V['W']=np.column_stack(K);head=[J['graph'],sum(q),len(rids),len(K),len(q),*map(int,order),*DS,*targets,*q];
  with Path(out).open('wb')as f:np.asarray(head,dtype='<i4').tofile(f);V.tofile(f)
 else:
  with Path(out).open('w')as f:
   def s(t):print(*t,file=f)
   s((J['graph'],sum(q),len(rids),len(K),len(q)));s(map(int,order));s(DS);s(targets);s(q)
   for i,id in enumerate(rids):
    mask=int.from_bytes(bs[id].tobytes(),'little');s([id,cap[id],gg[i],*R[id],mask%(1<<64),mask>>64,*[a[i]for a in K]])
 print('packed chain',ii,order,len(rids),len(K),'stage zero shapes',sizes,flush=True)
if __name__=='__main__':make(sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4],sys.argv[5],sys.argv[6]if len(sys.argv)>6 else None)

~~~~~~


<a id="item-0d745c51ed9b"></a>

### astra_max_plane/seven19_pair_template_graphs.py

~~~~~~py
"""Which five-dimensional sevenfold 17-sheet contractions are ALREADY FORCED TO HAVE >=7 actual cuts by the exact 46080 six-cut template theorem? Generate directly from 1024 native templates of the reference excess; all remaining orientations are obtained by S6 relabeling."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter,defaultdict
from functools import cache
import json,numpy as np,sys
P=Path(__file__).parent;E=list(combinations(range(8),2));F=list(combinations(range(6),2))
@cache
def load():
 f=P/'certificate_examples'/'five17_sixcut_templates.json.gz'
 import gzip
 with gzip.open(f,'rt')as fp:r=json.load(fp)
 masks={sum(1<<i for i,q in enumerate(row)if q)for ids,row in r};per=[[1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in permutations(range(6))];G=set()
 for g in masks:
  I=[j for j in range(15)if g>>j&1]
  for p in per:G.add(sum(p[j]for j in I))
 A=np.zeros(32768,dtype='uint8');A[list(G)]=1
 for i in range(15):
  ii=np.arange(32768);ix=ii[(ii>>i&1)==0];A[ix]|=A[ix|(1<<i)]
 return A,G
def blocks(ed,sub):
 d=[{i}for i in range(8)]
 for i,j in sub:
  a=next(s for s in d if i in s);b=next(s for s in d if j in s)
  if a is not b:d.remove(a);d.remove(b);d.append(a|b)
 return sorted(d,key=min)
def get(g,all0=False):
 A,_=load();ed=[e for j,e in enumerate(E)if g>>j&1];pair={}
 for sub in combinations(ed,2):
  blk=blocks(ed,sub);mp={i:j for j,s in enumerate(blk)for i in s};qs=[tuple(sorted((mp[i],mp[j])))for i,j in ed if (i,j)not in sub];assert all(i!=j for i,j in qs)and len(qs)==len(set(qs));fix=sum(1<<F.index(q)for q in qs);pair[sub]=(blk,fix,int(A[fix]))
 return pair
def input83(f):
 stop4={118886432,206578368,206966848,218408992};stop7={177344576,220334112,220336160,220336192};out=[]
 for ll in Path(f).read_text().splitlines():
  g,p,tr=map(int,ll.split());ed={e for j,e in enumerate(E)if g>>j&1}
  if not 5<=p<=8 or tr or g in stop4|stop7:continue
  def a(i,j):return tuple(sorted((i,j))) in ed
  if any(sum(a(i,s)and a(j,s)for s in range(8)if s not in(i,j))>=2 for i,j in E):continue
  out.append(g)
 return out
if __name__=='__main__':
 A,G=load();Z=input83(sys.argv[1]);print('6-cut5D true graphs',len(G),'subgraphs',int(A.sum()),'7D',Counter(g.bit_count()for g in Z));assert len(Z)==83;seen=Counter();l=[]
 for g in Z:
  h=get(g);n=sum(not y[-1]for y in h.values());seen[g.bit_count(),n]+=1;l.append((g,g.bit_count(),n))
 print('graph edge-pairs forced >=7',sorted(seen.items()));Path(sys.argv[2]).write_text('\n'.join(' '.join(map(str,x))for x in l)+'\n')

~~~~~~


<a id="item-19ee3ad7fcdc"></a>

### astra_max_plane/seven19_paired_chain.py

~~~~~~py
"""Replace the universal S8 flag by the four-pair wreath-product stabilizer flag. Leaf is still the same labelled 127 point capacities; every child allocation is enumerated. Used only for the perfect matching cut graph."""
from pathlib import Path
import sys
s=(Path(sys.argv[1])).read_text()
s=s.replace('int pkey(int i,int fm)',r'''array<array<int,2>,4>pairs;
int pairkey(int i,int l){int a=i+1;auto tag=[&](int t){array<int,4>v;for(int j=0;j<4;j++){int x=t>>pairs[j][0]&1,y=t>>pairs[j][1]&1;v[j]=j<l?2*x+y:x+y;}sort(v.begin()+l,v.end());int k=0;for(int z:v)k=4*k+z;return k;};return min(tag(a),tag(255^a));}
int ignorekey(int i,int fm)''')
s=s.replace('for(int l=0;l<8;l++){auto&o=L[l]','for(int l=0;l<5;l++){auto&o=L[l]').replace('int k=pkey(i,fm);','int k=pairkey(i,l);')
a='map<array<int,9>,int>mp;for(int i=0;i<A.size();i++){auto k=A[i].a;for(int j=0;j<8;j++)k[1+j]=A[i].a[1+ord[j]];sort(k.begin()+1+l,k.end());'
b='map<pair<array<int,9>,int>,int>mp;for(int i=0;i<A.size();i++){auto c=A[i].a;array<array<int,2>,4>p;for(int j=0;j<4;j++){p[j]={A[i].a[1+pairs[j][0]],A[i].a[1+pairs[j][1]]};if(j>=l)sort(p[j].begin(),p[j].end());}sort(p.begin()+l,p.end());for(int j=0;j<4;j++){c[1+2*j]=p[j][0];c[2+2*j]=p[j][1];}auto k=make_pair(c,A[i].type);'
assert a in s;s=s.replace(a,b).replace('assert(s.size()==1||s.size()==2);','assert(s.size()>=1&&s.size()<=4);').replace('if(l==7){win=true;','if(l==4){win=true;')
a='if(o.kid[x].size()==2){int a=o.kid[x][0],b=o.kid[x][1];if(pc(nx.P[a])>pc(nx.P[b]))swap(a,b);axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[x]-nx.de[b]);}'
b='if(o.kid[x].size()>1){int rem=cm[x]-o.de[x];for(int j:o.kid[x]){axis.push_back(j);lo.push_back(nx.de[j]);hi.push_back(nx.de[j]+rem);}}'
assert a in s;s=s.replace(a,b)
s=s.replace('for(int&i:ord)f>>i;for(int&i:D)', 'for(int&i:ord)f>>i;int ma[8];fill(ma,ma+8,-1);int bit=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,bit++)if(g>>bit&1){assert(ma[i]<0&&ma[j]<0);ma[i]=j;ma[j]=i;}int pn=0;for(int i:ord)if(ma[i]>=0){int j=ma[i];pairs[pn++]={i,j};ma[i]=ma[j]=-1;}assert(pn==4);for(int&i:D)')
# For multiple distinct root bins satisfying ONE feature quota, never demand the whole quota in each bin.
s=s.replace('int m=o.b.size(),nc=K+o.P.size();','int m=o.b.size(),nc=K+o.P.size();vector<int>nper(quota.size());for(auto&b:o.b)nper[b.ty]++;')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);','int mi=nper[b.ty]==1?max(0,quota[b.ty]):0,mx=min(b.cap,quota[b.ty]>=0?quota[b.ty]:h);')
s=s.replace('Sel s;vector<int>y(nc);auto root=', 'Sel s;vector<int>y(nc),left=quota;vector<int>last(quota.size(),-1);for(int i=0;i<m;i++)last[o.b[ids[i]].ty]=i;auto root=')
s=s.replace('int mi=max(0,quota[b.ty]),mx=min({rem,b.cap,quota[b.ty]>=0?quota[b.ty]:h});for(int z=mi;z<=mx;z++){if(z)s.emplace_back(j,z);','int mi=last[b.ty]==i?max(0,left[b.ty]):0,mx=min({rem,b.cap,quota[b.ty]>=0?left[b.ty]:h});for(int z=mi;z<=mx;z++){if(quota[b.ty]>=0)left[b.ty]-=z;if(z)s.emplace_back(j,z);')
s=s.replace('r(r,i+1,rem-z);for(int k=0;k<nc;k++)','r(r,i+1,rem-z);if(quota[b.ty]>=0)left[b.ty]+=z;for(int k=0;k<nc;k++)')
Path(sys.argv[2]).write_text(s)

~~~~~~


<a id="item-0636aa510cce"></a>

### astra_max_plane/seven19_partition_constraints.py

~~~~~~py
"""Every folded Boolean subcube must still support f(dim,7) affine sheets. Joint capacity: columns whose restriction is empty count against the same finite budget (including graph cuts)."""
from functools import cache
from itertools import combinations
import numpy as np
E=list(combinations(range(8),2));f=[0,7,11,13,15,17,18]
def dummy():pass
@cache
def allfold():
 parts=[];block=[1]
 def gen(i):
  if i==8:
   b=len(block)
   if not 2<=b<=7:return
   # normalized masks with distinguished bit 7 absent
   off=next(a for a in block if a&128);sets=[0]
   for a in block:
    if a!=off:sets += [y|a for y in sets]
   h=sum(1<<s for s in sets if s);internal=sum(1<<k for k,(u,v)in enumerate(E)if any((a>>u&1)and(a>>v&1) for a in block));parts.append((h,internal,19-f[b-1],b));return
  for j in range(len(block)):
   block[j]|=1<<i;gen(i+1);block[j]^=1<<i
  block.append(1<<i);gen(i+1);block.pop()
 gen(1);assert len(parts)==4138;return parts
def constraints(g,bits,t,initial=None):
 ch=np.frombuffer(np.ascontiguousarray(bits).tobytes(),dtype='<u8').reshape(-1,2);n=len(ch);out={};removed=np.zeros(n,dtype=bool);folds=allfold()
 for h,inner,C,b in folds:
  if b==2:continue
  cap=C-(inner&g).bit_count();assert cap>=0
  if cap>=t:continue
  v=((ch[:,0]&np.uint64(h&((1<<64)-1))==0)&(ch[:,1]&np.uint64(h>>64)==0));s=int(v.sum())
  if not s:continue
  if cap==0:removed |= v;continue
  if initial is not None and int(initial@v)<=cap:continue
  key=np.packbits(v,bitorder='little').tobytes()
  if key in out:out[key]=min(out[key],cap)
  else:out[key]=cap
 return removed,[np.unpackbits(np.frombuffer(k,dtype=np.uint8),bitorder='little')[:n].astype(bool)for k in out],list(out.values())

~~~~~~


<a id="item-52026adcc27a"></a>

### astra_max_plane/seven19_pick_first_sources.py

~~~~~~py
"""Branch on the most constrained initial two-fresh-cut requirement (p=6) or one-fresh-cut requirement (p=7). Unselected physical responders need not be absent. Select only enough rows for designated directions, quotient by honest source set symmetry; never assume a symmetric solution. Positive trace direct generator includes nonmaximal actual wedges."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
from seven19_trigger_sources import gen,E
from seven19_seed_price_replay import CUT
from seven19_direct_fold_conflict import reject
import json,sys
def go(g,dep,dst):
 g=int(g);dep=int(dep);z=Path(dst);z.mkdir(exist_ok=True,parents=True);p=g.bit_count();assert p in(6,7);G=[q for j,q in enumerate(E)if g>>j&1];B=[CUT[e]for e in G];old,R=gen(G);T=sorted(R);given=8-p;Gset=set(G);A=[]
 for per in permutations(range(8)):
  if {tuple(sorted((per[a],per[b])))for a,b in G}!=Gset:continue
  m=[0]
  for i in range(7):m+=[v|1<<per[i]for v in m]
  A.append([min(x,255^x)for x in m])
 @lru_cache(None)
 def tr(h):return [sum(1<<m[i]for i in range(1,128)if h>>i&1)for m in A]
 def canonical(S):return min(tuple(sorted(t))for t in zip(*(tr(h)for h in S)))if S else tuple()
 frontier={()};end=set()
 for stage in range(dep):
  nxt=set();k=diag=0
  for S in sorted(frontier):
   bb=B+list(S);
   if reject(G,bb):diag+=1;continue
   missing=[]
   for j in range(p):
    demand=given-sum(R[h][0][j]>=0 for h in S)
    if demand<=0:continue
    V=[h for h in T if h not in S and R[h][0][j]>=0];qs=[]
    for h in combinations(V,demand):
     if not reject(G,bb+list(h)):qs.append(h)
    missing.append((len(qs),j,qs))
   if not missing:end.add(S);continue
   n,j,Q=min(missing);k+=n
   for h in Q:nxt.add(canonical(S+h))
  print(g,'stage',stage,'opening',len(frontier),'direct overlap',diag,'labelled append',k,'next',len(nxt),'early complete',len(end),flush=True);frontier=nxt
 for i,S in enumerate(sorted(end|frontier)):(z/f'{g}_{i}.json').write_text(json.dumps(dict(g=g,H=list(map(str,S))),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-6a4ab9bfe3e7"></a>

### astra_max_plane/seven19_pointpriced_graded.py

~~~~~~py
"""Complete 7D graph replay with a preliminary native per-signature integer price. We never import a maximum from an LP/search output. All maxima are regenerated from all 1490 relevant Cramer orbits (plus the cut-preserving wedge when appropriate). Nonnegative prices remove impossible spectra and give safe per-orientation minima in the remaining spectra."""
from pathlib import Path
import gzip,json,tempfile,sys,os,subprocess
from seven19_fast_cert_audit import get,run
from seven19_native_price_spectra import run as raw
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def arc(g):return C/f'seven19_p5_g{g}_pointprices.json.gz'
def compile_(dst):
 e=Path(dst)/'native-marginal';subprocess.run(['c++','-O3','-std=c++17',P/'seven19_native_price_spectra.cpp','-o',e],check=True);return str(e)
def ap(c):
 e,h=c.split('|');return [list(map(int,e.split())),[list(map(int,z.split(':')))for z in h.split()]]
def test(g,tab,spec,files,ds,gen=None):
 jj=json.load(gzip.open(arc(g),'rt'));L=Path(spec).read_text().splitlines();P0=list(map(ap,L));assert len(L)==6414
 with tempfile.TemporaryDirectory()as d:
  d=Path(d);src=d/'prices';src.write_text(json.dumps(dict(g=g,weights=jj['W'],final_integer=True)));scan=Path(ds);scan.mkdir(exist_ok=True,parents=True);raw(g,tab,spec,src,scan,compile_(d));a=json.loads((scan/'proof').read_text());assert jj['valid']==a['ids']and jj['W']==a['weights'];cov=set(range(len(L)))-set(a['ids']);print('PASS first integral option envelope:',len(cov),'discarded,',len(a['ids']),'retained',flush=True)
  for ti,(ids,env,T)in enumerate(jj['tiers']):
   assert len(ids)==len(set(ids))and set(ids)<=set(a['ids']);op=Path(files[ti])
   if gen:
    sd=Path(gen[0])/f'g{g}-{ti}.spectra';sd.write_text(''.join(L[i]+'\n'for i in ids));ee={**gen[1],**env,'SEVEN_PACKED_ONLY':'1','SEVEN_GROUP_PRICE':str(scan/'proof')}
    if not op.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,sd,op],env=ee,check=True)
   J=get(op);assert J['graph']==g and J['profiles']==[P0[k]for k in ids];cur={ids[int(i)]for i in T};assert not cov&cur;cov|=cur
   pf=d/f'pc{ti}.gz'
   with gzip.open(pf,'wt')as f:json.dump(T,f)
   del J
   # The independent verifier exits after each tier so large working arrays are released.
   subprocess.run([sys.executable,P/'seven19_fast_cert_audit.py','--subset',op,pf],check=True)
  if 'native' in jj:
   flags,ids,R=jj['native'];assert len(ids)==len(set(ids))and set(ids)<=set(a['ids'])and set(map(int,R))==set(ids)and not cov&set(ids);op=Path(files[-1]);
   if gen:
    sd=Path(gen[0])/f'g{g}-native.spectra';sd.write_text(''.join(L[i]+'\n'for i in ids));ee={**gen[1],**flags,'SEVEN_PACKED_ONLY':'1','SEVEN_GROUP_PRICE':str(scan/'proof')}
    if not op.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,sd,op],env=ee,check=True)
   J=get(op);assert J['graph']==g and J['profiles']==[P0[k]for k in ids]and len(J['layers'])==127
   from seven19_native_terminal import replay
   replay(op,tab,ids,R,d);cov.update(ids)
  assert len(cov)==len(L);print('PASS',g,'all 6414 original spectra via independent marginal pricing and exact labelled integer trees',flush=True)
def pack(g,rr):
 rr=Path(rr);base=rr/f'price-{g}';a=json.loads((base/'proof').read_text());R=[];files=[];possible=set(a['ids']);cov=set()
 for path,flags in [(base,{}),(rr/f'h{g}',{'SEVEN_MORE_SIX_GRAPH':'1'}),(rr/f'k{g}',{'SEVEN_MORE_SIX_GRAPH':'1','SEVEN_MARKED_LABELS':'034'}),(rr/f'z{g}',{'SEVEN_MORE_SIX_GRAPH':'1','SEVEN_MATCH_PERSIST':'1','SEVEN_MARKED_LABELS':'13'})]:
  if not (path/'deep.json').is_file():continue
  ids=json.loads((path/'ids').read_text());T={};J=get(path/'deep.json');O=J['options']
  for k,old in enumerate(ids):
   if old in cov:continue
   for dr in ['cases','long','last']:
    f=path/dr/f'case{k:04d}.json'
    if f.exists():
     z=json.loads(f.read_text())
     if z['st']=='NO':T[k]=(['empty']if any(not len(O[str(i)])for i,n in J['profiles'][k][1])else z['tree']);cov.add(old);break
  if T:R.append((ids,flags,T));files.append(path/'deep.json')
 print('grade sizes including first price',6414-len(possible),[len(t)for i,e,t in R],'remaining',sorted(possible-cov),flush=True)
 doc=dict(W=a['weights'],valid=a['ids'],tiers=R)
 if cov!=possible:
  nf=rr/f'native-specs-{g}.json'
  if not nf.exists():return False
  N=json.loads(nf.read_text());flags,ids,records=N;assert set(ids)==set(map(int,records))==possible-cov;doc['native']=N;files.append(rr/f'z{g}'/'deep.json')
 with gzip.open(arc(g),'wt',compresslevel=9)as f:json.dump(doc,f,separators=(',',':'))
 test(g,rr/'base/walsh-q',rr/'p5',files,rr/f'cold-price-{g}');return True
def regenerate(g,dest,tab,spec,env):
 j=json.load(gzip.open(arc(g),'rt'));fs=[Path(dest)/f'g{g}-p{i}.json'for i in range(len(j['tiers']))]
 if 'native'in j:fs.append(Path(dest)/f'g{g}-native.json')
 test(g,tab,spec,fs,Path(dest)/f'rawprice{g}',(dest,env))
if __name__=='__main__':pack(int(sys.argv[1]),sys.argv[2])

~~~~~~


<a id="item-a8fda50be72f"></a>

### astra_max_plane/seven19_price_server.cpp

~~~~~~cpp
// Mapped exact native pricing, bounded working memory. Interactively calculate integral slopes, retain/search slots, report max-scoring labels for heuristic LP column generation.
#define main price_utility_unused
#include "seven_priced_columns.cpp"
#undef main
#include<sys/mman.h>
#include<sys/stat.h>
#include<fcntl.h>
#include<unistd.h>
int main(int ac,char**av){int fd=open(av[1],O_RDONLY);assert(fd>=0);struct stat st;fstat(fd,&st);size_t nn=st.st_size/sizeof(Col);assert(st.st_size%sizeof(Col)==0);auto *C=(Col*)mmap(nullptr,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(C!=MAP_FAILED);for(int s=1;s<128;s++){int u=__builtin_popcount((unsigned)s);layers[min(u,8-u)-1][s>>6]|=U(1)<<(s%64);}vector<int>act;int k=0,m=0,t=0,rho[128]{},lb=0;ios::sync_with_stdio(false);cin.tie(nullptr);char op;while(cin>>op){
 if(op=='G'){int g;cin>>g>>k>>m;int p=__builtin_popcount((unsigned)g);t=m-p;U positive[2]{};int sw=0;for(int s=1;s<128;s++){int ix=0,c=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++,ix++)if(g>>ix&1)c+=(s>>a^s>>b)&1;rho[s]=max(0,k-c);if(rho[s])positive[s>>6]|=U(1)<<(s%64);int z=__builtin_popcount((unsigned)s);sw+=wt[min(z,8-z)-1]*rho[s];}lb=sw-(t-1)*5040;act.clear();for(int i=0;i<nn;i++){auto&c=C[i];if(c.cost<lb)continue;U a=c.w[0]&positive[0],b=c.w[1]&positive[1];int cost=0;for(int h=0;h<4;h++)cost+=wt[h]*(__builtin_popcountll(a&layers[h][0])+__builtin_popcountll(b&layers[h][1]));if(cost>=lb)act.push_back(i);}cout<<lb<<' '<<act.size()<<endl;}
 else if(op=='F'){int k;cin>>k;vector<array<U,2>>cond(k);for(auto&v:cond)cin>>v[0]>>v[1];int z=0;for(int j:act){auto&r=C[j];bool b=true;for(auto&v:cond)if(!(r.w[0]&v[0])&&!(r.w[1]&v[1])){b=false;break;}if(b)act[z++]=j;}act.resize(z);cout<<z<<endl;}
 else if(op=='R'){int n,seed;cin>>n>>seed;mt19937 rng(seed);if(act.size()<=n){for(int i:act)cout<<i<<' ';}else{for(int i=0;i<n;i++)cout<<act[rng()%act.size()]<<' ';}cout<<endl;}
 else if(op=='I'){cout<<act.size()<<' ';for(int i:act)cout<<i<<' ';cout<<endl;}
 else if(op=='D'||op=='P'){int y[128]{},top;cin>>top;I need=0,hs=0;for(int s=1;s<128;s++){cin>>y[s];hs+=y[s];need+=I(rho[s])*y[s];}assert(hs<(1ll<<30));int lut[16][256]{};for(int i=0;i<16;i++)for(int b=1;b<256;b++)lut[i][b]=lut[i][b&(b-1)]+y[i*8+__builtin_ctz((unsigned)b)];vector<int>sc(act.size());int M=0;for(int i=0;i<act.size();i++){auto*b=(const unsigned char*)&C[act[i]];int h=0;for(int j=0;j<16;j++)h+=lut[j][b[j]];sc[i]=h;M=max(M,h);}cout<<M<<' '<<need<<' ';
 if(op=='D'){if(need>I(t)*M){act.clear();cout<<0<<endl;continue;}const I th=need-I(t-1)*M;int n=0;for(int i=0;i<act.size();i++)if(sc[i]>=th)act[n++]=act[i];act.resize(n);cout<<n<<endl;}
 else{int n=min<int>(top,act.size());if(n==0){cout<<0<<endl;continue;}vector<int>sh(sc);nth_element(sh.begin(),sh.begin()+n-1,sh.end(),greater<int>());int th=sh[n-1];cout<<n;for(int i=0;i<act.size();i++)if(sc[i]>th){cout<<' '<<act[i];n--;}for(int i=0;n>0&&i<act.size();i++)if(sc[i]==th){cout<<' '<<act[i];n--;}cout<<endl;}}
 }
 return 0;}

~~~~~~


<a id="item-1c74f71f30a2"></a>

### astra_max_plane/seven19_price_stream.cpp

~~~~~~cpp
// Single-pass, low-memory native price verifier for a batch of nonnegative 7D prices. Original 18-byte records come from the determinant-orbit generator on a PIPE; never writes or retains the multi-million-row direction table. Validates all double-fold flags from point incidence rather than accepting an opaque spectral code.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;using U=uint64_t;using E=array<int,2>;using V=array<U,2>;struct __attribute__((packed)) Row{U a,b;uint16_t f;};vector<int>Y,M;int main(int ac,char**av){assert(ac==4||ac==5);bool witness=ac==5;int g=atoi(av[1]);ifstream p(av[2]);int k;p>>k;assert(k>0&&k<4000);int w=(k+15)/16*16;vector<int>ay(137*w);for(int j=0;j<k;j++){int sum=0;for(int i=0;i<137;i++){int x;p>>x;assert(p&&x>=0);ay[i*w+j]=x;sum+=x;}assert(sum<=2000000);}vector<int>lut(16*256*w),fb(1024*w);for(int q=0;q<16;q++)for(int b=1;b<256;b++){int s=q*8+__builtin_ctz(b);auto*dest=&lut[(q*256+b)*w];auto*src=&lut[(q*256+(b&(b-1)))*w];for(int j=0;j<w;j++)dest[j]=src[j]+(s?ay[(s-1)*w+j]:0);}for(int b=1;b<1024;b++)for(int j=0;j<w;j++)fb[b*w+j]=fb[(b&(b-1))*w+j]+ay[(127+__builtin_ctz(b))*w+j];vector<V>bl;int e=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++,e++)if(g>>e&1){V t{};for(int s=1;s<128;s++)if(!((s>>i^s>>j)&1))t[s/64]|=U(1)<<(s%64);bl.push_back(t);}assert(bl.size()==5);V f[10];int f0=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)f[f0++]={bl[i][0]&bl[j][0],bl[i][1]&bl[j][1]};assert(f0==10);vector<int>z(w),best(w),bkt(8*w,-1);vector<Row>ext(8*w);vector<Row>rows(8192);long long n=0;for(;;){size_t cnt=fread(rows.data(),sizeof(Row),rows.size(),stdin);if(!cnt)break;n+=cnt;for(size_t i=0;i<cnt;i++){auto&r=rows[i];int fd=0;for(int j=0;j<10;j++){int q=__builtin_popcountll(r.a&f[j][0])+__builtin_popcountll(r.b&f[j][1]);assert(q>0&&q<=16);if(q==16)fd|=1<<j;}assert(fd==r.f);const unsigned char*b=(const unsigned char*)&r;copy_n(&fb[fd*w],w,z.data());for(int q=0;q<16;q++){const int*u=&lut[(q*256+b[q])*w];for(int j=0;j<w;j++)z[j]+=u[j];}for(int j=0;j<w;j++)best[j]=max(best[j],z[j]);if(witness){int b=((r.a^(r.b>>19))*11400714819323198485ULL)>>61;int offset=b*w;for(int j=0;j<k;j++)if(z[j]>bkt[offset+j]){bkt[offset+j]=z[j];ext[offset+j]=r;}}}}assert(n>1000000&&!ferror(stdin));ofstream o(av[3]);for(int j=0;j<k;j++)o<<best[j]<<"\n";if(witness){ofstream e(av[4],ios::binary);for(int b=0;b<8;b++)for(int j=0;j<k;j++)if(bkt[b*w+j]>=0)e.write((const char*)&ext[b*w+j],sizeof(Row));}cerr<<"single pass physical "<<n<<" rows, all "<<k<<" original prices maximized (no raw output file)"<<endl;}

~~~~~~


<a id="item-1d4612939982"></a>

### astra_max_plane/seven19_profiles_run.py

~~~~~~py
from seven19_warm_bounds import run
from pathlib import Path
import sys
inp,out,ms=sys.argv[1:4]
fs=sorted(Path(inp).glob('type*/*.npz'),key=lambda p:p.stat().st_size)
for f in fs:
 w=Path(out)/f.parent.name
 if (w/(f.stem+'.json')).exists():continue
 print('profile',f.parent.name,flush=True);run(f,float(ms),str(w))

~~~~~~


<a id="item-792c7bff0961"></a>

### astra_max_plane/seven19_quotient_cut_prices.py

~~~~~~py
"""Integer lower resource on EVERY diagonal quotient, not just those generated by presently selected cuts. d=4 is the new sharp modular price; 3,5,6 come from the actual-cut lemmas in this branch."""
from seven19_partition_constraints import allfold
import numpy as np,os
def quota_rows(g,bits,t,U=None):
 V=np.ascontiguousarray(bits).view('<u8').reshape(-1,2);n=len(V);out=[];rhs=[];seen={}
 # b = number of blocks, d=b-1; (alpha, budget) means alpha m'+ c' >= budget among actual nonempty quotient rows.
 D={4:(3,50),5:(3,55),6:(5,91),7:(6,114)}
 if os.environ.get("SEVEN_SHARP_FIVE"):D[6]=(3,57);D[7]=(7,133)
 for h,inner,_,b in allfold():
  if b not in D:continue
  a,k=D[b];c0=(a+1)*19-k-(a+1)*(inner&g).bit_count()
  c=np.bitwise_count(V[:,0]&np.uint64(h&((1<<64)-1)))+np.bitwise_count(V[:,1]&np.uint64(h>>64));r=np.where(c==0,a+1,np.where(c==1<<(b-2),0,1)).astype('int8')
  if not r.size:continue
  assert c0>=0
  if int(r.max())*t<=c0:continue
  key=r.tobytes();seen[key]=min(seen.get(key,10000),c0)
 for k,c in seen.items():out.append(np.frombuffer(k,dtype=np.int8));rhs.append(c)
 return out,rhs

~~~~~~


<a id="item-ff7dc12355b9"></a>

### astra_max_plane/seven19_quotient_fiber_primal.py

~~~~~~py
"""Try genuine 127-point realizations of integer coarse orbit profiles. A NO/timeout for one such spectrum never proves a 7D graph impossible. An actual YES is re-multiplied on the original binary grid, in integers."""
from pathlib import Path
import numpy as np,json,gzip,sys,os
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
from itertools import combinations
from seven19_bulk_orbit_prices import get
from functools import cache
def search(folder,orig,sec):
 folder,orig=map(Path,(folder,orig));ix=json.loads((folder/'ix').read_text());jj=folder/'deep.json';J=get(jj);Z=json.load(gzip.open(jj.with_suffix('.fiber.gz'),'rt'));V=Z['source'];P=Z['autos'];G=J['edges'];xs=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16);cut=np.array([(xs[:,i]!=xs[:,j]).astype(int)for i,j in G]);dem=7-cut.sum(axis=0);layer=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)])
 @cache
 def native(i,o):
  fam={tuple([r[0]]+[r[1+p0]for p0 in p])for r in V[str(i)][o]for p in P};R=np.array(sorted(fam),dtype=np.int16);M=(R[:,0:1]==R[:,1:]@xs.T).astype(np.int8);assert len(R)==len({r.tobytes()for r in M});return R,M
 count={'tried':0,'ruled-by-point':0,'feasible':0,'no-primal':0}
 for buf,k in enumerate(ix):
  z=json.loads((orig/'cases'/f'case{k:04d}.json').read_text());assert z['st']=='yes';e,p=J['profiles'][buf];L=[];I=[];a=0
  for i,m in p:
   n=len(J['options'][str(i)]);I.extend((i,j)for j in range(n))
  for j,q in z['wit']:
   i,o=I[j];r,M=native(i,o);L.append((r,M,q))
  count['tried']+=1
  req=np.r_[dem,-dem-np.array(e)[layer]];R=[a for a,m,q in L];T=[np.c_[m,-m]for a,m,q in L];Q=np.array([q for a,m,q in L]);hi=[np.full(len(m),q) for a,m,q in L];impossible=False
  for it in range(5):
   if any(h.sum()<q for h,q in zip(hi,Q)):impossible=True;break
   best=np.stack([u[h>0].max(axis=0) for u,h in zip(T,hi)]);room=Q@best-req
   if min(room)<0:impossible=True;break
   changed=False
   for j,h in enumerate(hi):
    dv=best[j]-T[j];H=np.minimum(h,np.min(np.where(dv>0,room//np.maximum(dv,1),100),axis=1))
    if not np.array_equal(h,H):hi[j]=H;changed=True
   if not changed:break
  if impossible or any(h.sum()<q for h,q in zip(hi,Q)):count['ruled-by-point']+=1;continue
  R0=np.concatenate([r[h>0]for r,h in zip(R,hi)]);X=np.concatenate([t[h>0,:127]for t,h in zip(T,hi)]);cap=np.concatenate([h[h>0]for h in hi]);gg=np.concatenate([np.full((h>0).sum(),j)for j,h in enumerate(hi)]);eq=(gg[None,:]==np.arange(len(hi))[:,None]).astype(int);con=LinearConstraint(csc_matrix(np.r_[X.T,eq]),np.r_[dem,Q],np.r_[dem+np.array(e)[layer],Q]);res=milp(np.zeros(len(X)),integrality=np.ones(len(X)),constraints=con,bounds=Bounds(0,cap),options={'time_limit':sec,'presolve':True,'mip_rel_gap':0})
  if res.x is not None:
   u=np.rint(res.x).astype(int)
   if u.sum()==19-len(G) and min(X.T@u-dem)>=0 and np.array_equal(eq@u,Q):
    raw=[(1,*[int(i in a)for i in range(8)])for a in G]+[tuple(map(int,r))for r,n in zip(R0,u) for _ in range(n)];v=np.array(raw,dtype=int);hits=(xs@v[:,1:].T==v[:,0]).sum(axis=1);assert len(v)==19 and min(hits)>=7
    ans=dict(graph=J['graph'],planes=raw,point_hits=hits.tolist(),orig=k);print('REAL NATIVE 19',ans,flush=True);(folder/'REAL19.json').write_text(json.dumps(ans));return
  count['no-primal']+=1
  if buf%20==0:print(buf,count,flush=True)
 print('tested slice',count,flush=True)
if __name__=='__main__':search(sys.argv[1],sys.argv[2],float(sys.argv[3]))

~~~~~~


<a id="item-d316f710c5d4"></a>

### astra_max_plane/seven19_rank_no_group.py

~~~~~~py
"""Independent labelled audit input: keep the entire finite source-row list but remove every nonidentity group action. This is not a symmetry breaking assumption. Optionally reverse the list of sections to decouple adaptive search order."""
from pathlib import Path
import sys
def go(original,output):
 a=Path(original).read_text().splitlines();g,l,n,na,*rest=map(int,a[0].split());md=2+n;assert list(map(int,a[md].split()))==list(range(n));assert len(a)==md+na+1701;Path(output).write_text(' '.join(map(str,[g,l,n,1,*rest]))+'\n'+'\n'.join(a[1:md]+[a[md]]+list(reversed(a[md+na:])))+'\n')
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-4f00a86ff9a4"></a>

### astra_max_plane/seven19_real_localspace.cpp

~~~~~~cpp
// Enumerate ALL actual maximal-real replacement triples for any nominated rows, by affine equation-space branching. No heuristically missing real normal; no restricted signs, repetitions allowed.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using R=array<int,8>;int Iv[127],baseId[18],K;vector<R>norms;vector<U>cols;unordered_map<U,int>byMask;U col(R r){int a[64]{};U m=0;for(int s=1;s<64;s++){a[s]=a[s&(s-1)]+r[1+__builtin_ctz((unsigned)s)];if(a[s]==r[0])m|=1ull<<s;}return m;}
struct H{int b[6][7]{};U can=~U(1),yes=0;};vector<H>sp;unordered_map<U,int>stateid;unordered_map< U,int>edge;struct AH{size_t operator()(array<int,5>const&x)const{size_t k=0;for(int i:x)k=k*1000003+i;return k;}};unordered_set<array<int,5>,AH>seen;unordered_map<int,vector<int>>extensions;
int red(int*v,H const&h){for(int j=0;j<6;j++)if(h.b[j][j]&&v[j]){int t=v[j];for(int s=j;s<7;s++)v[s]=(v[s]-t*h.b[j][s]+127*127)%127;}for(int j=0;j<6;j++)if(v[j])return j;return v[6]?-2:-1;}
int add(int id,int x){U key=(U(id)<<6)|x;auto it=edge.find(key);if(it!=edge.end())return it->second;H h=sp[id];int v[7]{};for(int k=0;k<6;k++)v[k]=(x>>k)&1;v[6]=1;int j=red(v,h);if(j<0)return j==-2?-1:id;int m=Iv[v[j]];for(int i=j;i<7;i++)h.b[j][i]=v[i]*m%127;h.can=h.yes=0;for(int s=1;s<64;s++){int w[7]{};for(int i=0;i<6;i++)w[i]=(s>>i)&1;w[6]=1;int q=red(w,h);if(q!=-2)h.can|=1ull<<s;if(q==-1)h.yes|=1ull<<s;}auto t=stateid.find(h.yes);if(t!=stateid.end())return edge[key]=t->second;int n=sp.size();sp.push_back(h);stateid[h.yes]=n;return edge[key]=n;}
vector<int> deficient,sel,base,req,mark;set<vector<int>>examples;long long nodes=0,finals=0;long long cap=0;bool opened=false;
vector<int>&ext(int id){auto i=extensions.find(id);if(i!=extensions.end())return i->second;auto&v=extensions[id];U b=sp[id].yes;for(int j=0;j<cols.size();j++)if((cols[j]&b)==b)v.push_back(j);return v;}
void output(array<int,5> const&v,int i,vector<int>&x){if(i==K){vector<int>z=x;for(int j=0;j<18;j++)if(!binary_search(sel.begin(),sel.end(),j))z.push_back(baseId[j]);sort(z.begin(),z.end());if(examples.insert(z).second){for(int h:z)for(int a:norms[h])cout<<a<<' ';cout<<endl;}return;}for(int a:ext(v[i])){x.push_back(a);output(v,i+1,x);x.pop_back();}}
void dfs(array<int,5>v){if(opened)return;sort(v.begin(),v.begin()+K);if(!seen.insert(v).second)return;if(++nodes>cap&&cap){opened=true;return;}int choose=-1,need=0,best=1000000,AM=0;for(int s:deficient){int a=0,m=0;for(int i=0;i<K;i++){if(sp[v[i]].yes>>s&1)a++;else if(sp[v[i]].can>>s&1)m|=1<<i;}int b=req[s]-a,h=__builtin_popcount((unsigned)m);if(b<=0)continue;if(b>h)return;int v0=(b==h?-300:40*(h-b)-b)+max(0,h-2);if(v0<best){best=v0;choose=s;need=b;AM=m;}}
if(choose<0){finals++;vector<int>x;output(v,0,x);return;}
for(int c=AM;c;c=(c-1)&AM)if(__builtin_popcount((unsigned)c)==need){auto w=v;for(int i=0;i<K;i++)if(c>>i&1){w[i]=add(v[i],choose);assert(w[i]>=0);}dfs(w);}}
int main(int ac,char**av){for(int i=1;i<127;i++)for(int j=1;j<127;j++)if(i*j%127==1)Iv[i]=j;ifstream f(av[1]),bf(av[2]),task(av[3]);int d,w;while(f>>d>>w){R r{d};for(int i=1;i<8;i++)f>>r[i];do{U u=col(r);byMask[u]=cols.size();cols.push_back(u);norms.push_back(r);}while(next_permutation(r.begin()+1,r.end()));}assert(cols.size()==223559&&byMask.size()==223559);int full[64]{};for(int i=0;i<18;i++){R r{1};for(int j=1;j<8;j++)bf>>r[j];baseId[i]=byMask.at(col(r));for(int s=1;s<64;s++)full[s]+=(cols[baseId[i]]>>s)&1;}K=atoi(av[4]);cap=atoll(av[5]);int i0;long long nts=0;while(task>>i0){sel={i0};for(int j=1;j<K;j++){int a;task>>a;sel.push_back(a);}assert(is_sorted(sel.begin(),sel.end()));req.assign(64,0);deficient.clear();for(int s=1;s<64;s++){req[s]=7-full[s];for(int i:sel)req[s]+=(cols[baseId[i]]>>s)&1;if(req[s]>0)deficient.push_back(s);}if(ac>6){unsigned seed=atoi(av[6]);for(int j:sel)seed=seed*37+j;mt19937 rng(seed);shuffle(deficient.begin(),deficient.end(),rng);}
sp.assign(1,H());stateid.clear();stateid[0]=0;edge.clear();extensions.clear();seen.clear();nodes=finals=0;opened=false;dfs({});cerr<<"case";for(int s:sel)cerr<<' '<<s;cerr<<" status "<<(opened?"OPEN":"complete")<<" nodes "<<nodes<<" leaves "<<finals<<" distinct-covers "<<examples.size()<<'\n';nts+=nodes;}cerr<<"total nodes "<<nts<<" covers "<<examples.size()<<'\n';}

~~~~~~


<a id="item-b06130cb52b5"></a>

### astra_max_plane/seven19_relabel_prices.py

~~~~~~py
"""Transfer cost vectors between two actual augmented graphs. This is only candidate generation: physical support cap must be *recomputed* in the destination graph. Align as many real edges as possible, keeping one explicit representative per pair of graph actions."""
import itertools,sys,numpy as np
from pathlib import Path
E=list(itertools.combinations(range(8),2));F=list(itertools.combinations(range(5),2))
def go(g,h,src,out,limit=3):
 A=[e for j,e in enumerate(E)if g>>j&1];B=[e for j,e in enumerate(E)if h>>j&1];L=list(itertools.permutations(range(8)));dst=[p for p in L if {tuple(sorted((p[i],p[j])))for i,j in B}==set(B)];srcaut=[p for p in L if {tuple(sorted((p[i],p[j])))for i,j in A}==set(A)];mp={}
 best=max(len({tuple(sorted((p[i],p[j])))for i,j in A}&set(B)) for p in L)
 for p in L:
  aa=[tuple(sorted((p[i],p[j])))for i,j in A];score=len(set(aa)&set(B))
  if score<best:continue
  key=min(tuple(sorted(tuple(sorted((q[i],q[j])))for i,j in aa))for q in dst)
  if key not in mp:mp[key]=p
  if sum(p[i]==i for i in range(8))>sum(mp[key][i]==i for i in range(8)):mp[key]=p
 ds=np.loadtxt(src,dtype='i4',skiprows=1);cand=[]
 for p in sorted(mp.values(),key=lambda p:-sum(p[i]==i for i in range(8)))[:limit]:
  ed=[tuple(sorted((p[i],p[j])))for i,j in A];m={i:B.index(q)for i,q in enumerate(ed)if q in B};a=sorted(set(range(5))-set(m));b=sorted(set(range(5))-set(m.values()));m.update(zip(a,b));pt=[]
  for s in range(1,128):
   u=sum(1<<p[i]for i in range(7)if s>>i&1);pt.append(min(u,u^255)-1)
  seq=pt+[127+F.index(tuple(sorted((m[i],m[j]))))for i,j in F];cand.extend(ds[:,np.argsort(seq)].tolist())
 cs=sorted(set(map(tuple,cand)));Path(out).write_text(str(len(cs))+'\n'+''.join(' '.join(map(str,x))+'\n'for x in cs));print('destination candidate relabels',len(mp),'used',min(limit,len(mp)),'prices',len(cs),flush=True)
if __name__=='__main__':go(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4],int(sys.argv[5])if len(sys.argv)>5 else 3)

~~~~~~


<a id="item-7ce1f432bbd0"></a>

### astra_max_plane/seven19_residual_lift.cpp

~~~~~~cpp
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;int mat[18][7],ns=18;vector<vector<U>>hits;array<unsigned,18>ANS{};long long nodes;int go(array<unsigned,18>v){nodes++;for(;;){int yes[64]{},can[64]{};bool fixed=true;for(int i=0;i<ns;i++){U a=0,b=~0ull;for(auto w=v[i];w;w&=w-1){U j=hits[i][__builtin_ctz(w)];a|=j;b&=j;}for(U w=a;w;w&=w-1)can[__builtin_ctzll(w)]++;for(U w=b;w;w&=w-1)yes[__builtin_ctzll(w)]++;fixed&=!(v[i]&(v[i]-1));}
bool ch=false;int sx=-1,score=-200000;for(int s=0;s<64;s++){if(can[s]<6)return 0;if(yes[s]>=6)continue;if(can[s]==6){for(int i=0;i<ns;i++)if(v[i]&(v[i]-1)){for(auto w=v[i];w;w&=w-1)if(hits[i][__builtin_ctz(w)]>>s&1){v[i]=w&-w;ch=true;break;}}if(ch)break;}int t=-100*(can[s]-6)+yes[s];if(t>score){score=t;sx=s;}}
if(ch)continue;if(sx<0){ANS=v;return 1;}assert(!fixed);int ii=-1,jj=-1,bb=-1;for(int i=0;i<ns;i++)if(v[i]&(v[i]-1))for(auto w=v[i];w;w&=w-1){int j=__builtin_ctz(w);if(hits[i][j]>>sx&1){int h=__builtin_popcountll(hits[i][j]);if(h>bb){bb=h;ii=i;jj=j;}}}assert(ii>=0);auto z=v;z[ii]=1u<<jj;if(go(z))return 1;v[ii]^=1u<<jj;return go(v);}}
int main(int ac,char**av){array<int,18>den{};ifstream f(av[1]);int id=0;while(f>>den[0]){for(int i=0;i<18;i++){if(i)f>>den[i];for(int&j:mat[i])f>>j;}id++;for(int a=0;a<7;a++){hits.clear();nodes=0;array<unsigned,18>v{};vector<vector<int>>choice;for(int i=0;i<18;i++){int z[64]{},b[6],t=0;for(int j=0;j<7;j++)if(j!=a)b[t++]=mat[i][j];map<int,U>h;for(int s=0;s<64;s++){z[s]=s?z[s&(s-1)]+b[__builtin_ctz((unsigned)s)]:0;h[den[i]-z[s]]|=1ull<<s;}vector<U>L;vector<int>cc;for(auto[p,k]:h){L.push_back(k);cc.push_back(p);}hits.push_back(L);choice.push_back(cc);v[i]=(1u<<L.size())-1;}int res=go(v);if(res){ofstream z(av[2]);z<<"{\"n\":7,\"k\":7,\"m\":19,\"planes\":[{\"den\":1,\"mult\":1,\"normal\":[0,0,0,0,0,0,1]}";for(int i=0;i<18;i++){z<<",{\"den\":"<<den[i]<<",\"mult\":1,\"normal\":[";for(int j=0;j<7;j++)if(j!=a)z<<mat[i][j]<<',';z<<choice[i][__builtin_ctz(ANS[i])]<<"]}";}z<<"]}\n";cout<<"YES "<<id<<" split "<<a<<endl;return 0;}}cout<<id<<" negative"<<endl;}}

~~~~~~


<a id="item-839bef6a07ca"></a>

### astra_max_plane/seven19_residual_stage.py

~~~~~~py
"""Create the remaining original Walsh frequencies without ever marking quotient YES as proof; call in independent stage, store the original-to-local correspondence."""
from pathlib import Path
import sys,json
def sel(pr,root,out,initial=None):
 P=Path(pr).read_text().splitlines();ids=list(range(len(P)))if initial is None else json.loads(Path(initial).read_text());assert len(ids)==len(P);st={};rem=[]
 for k,l in enumerate(P):
  f=Path(root)/f'case{k:04d}.json';v=json.loads(f.read_text())['st']if f.exists()else 'missing';st[v]=st.get(v,0)+1
  if v!='NO':rem.append(k)
 path=Path(out);path.mkdir(exist_ok=True,parents=True);(path/'ids').write_text(json.dumps([ids[k]for k in rem]));(path/'spec').write_text(''.join(P[k]+'\n'for k in rem));print(str(root),st,'all residual true source profiles',len(rem),flush=True)
if __name__=='__main__':sel(*sys.argv[1:])

~~~~~~


<a id="item-8bbc25cf8e5f"></a>

### astra_max_plane/seven19_response_bounds.py

~~~~~~py
from pathlib import Path
from seven19_backbone_local import faces
import numpy as np,sys
def make(r):
 r=Path(r);r.mkdir(exist_ok=True,parents=True)
 for L in range(2,8):
  f=faces();qs=[sum((L+1)**j for j in range(7)if a>>j&1)for a in f];s={0}
  for _ in range(L):s={a+b for a in s for b in qs}
  arr=np.zeros((L+1)**7,'u1');arr[list(s)]=1;x=arr.reshape((L+1,)*7)
  for j in range(7):
   u=x.swapaxes(j,0)
   for i in range(L-1,-1,-1):u[i]|=u[i+1]
  arr.tofile(r/f'q{L}');print(L,int(arr.sum()),flush=True)
if __name__=='__main__':make(sys.argv[1])

~~~~~~


<a id="item-b36a106d01b5"></a>

### astra_max_plane/seven19_response_hull.py

~~~~~~py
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

~~~~~~


<a id="item-355ff14128c8"></a>

### astra_max_plane/seven19_response_local.cpp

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
using namespace std;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,15>;template<typename A>void read0(ifstream&f,A* a,int n){f.read((char*)a,sizeof(A)*n);assert(f);}vector<int>face,on[15],byMust[32768];int pc(int m){return __builtin_popcount((unsigned)m);}struct State{int m[7]{};};unordered_map<K,bool>memo[8];long long vis[8]{},miss[8]{};K putkey(const State&d,int n){K k=0;for(int j=0;j<15;j++){int c=0;for(int i=0;i<n;i++)c+=(d.m[i]>>j)&1;k|=(K)c<<(3*j);}return k;}
bool solve(State t,int n){if(!t.m[0])return true;if(!n || (n<7&&t.m[n]))return false;int need=t.m[0],must=t.m[n-1],tot=0;for(int i=0;i<n;i++)tot+=pc(t.m[i]);if(tot>8*n)return false;if(n==1){for(int m:byMust[must])return true;return false;}K ky=putkey(t,n);auto&ca=memo[n];auto it=ca.find(ky);if(it!=ca.end())return it->second;vis[n]++;bool yes=0;int mx=n-1;while(mx>=0&&!t.m[mx])--mx;vector<int>cand;int worst=999,p=-1;for(int h=t.m[mx];h;h&=h-1){int j=__builtin_ctz(h),ct=0;for(int m:byMust[must])if(m>>j&1&&pc(m&need)>=tot-8*(n-1))ct++;if(ct<worst)p=j,worst=ct;}if(worst){vector<pair<int,int>>rank;for(int m:byMust[must])if(m>>p&1&&pc(m&need)>=tot-8*(n-1)){int w=0;for(int j=0;j<n;j++)w+=(j+1)*(j+1)*pc(m&t.m[j]);rank.push_back({-w,m});}sort(rank.begin(),rank.end());for(auto[pr,m]:rank){State child;for(int i=0;i+1<n;i++)child.m[i]=(t.m[i]&~m)|(t.m[i+1]&m);if(solve(child,n-1)){yes=true;break;}}}if(!yes)miss[n]++;if(ca.size()>220000)ca.clear();ca.emplace(ky,yes);return yes;}
int main(int ac,char**av){assert(ac>=4);string root=av[1];int left=atoi(av[2]);assert(left>=2&&left<=7);ifstream q(root+"/local4.dat",ios::binary);int nf;read0(q,&nf,1);vector<uint16_t>w(nf);read0(q,w.data(),nf);for(int m:w){assert(pc(m)<=8);for(int t=m;;t=(t-1)&m){byMust[t].push_back(m);if(!t)break;}}array<S,1050>sl{};read0(q,sl.data(),1050);for(int z=3;z<ac;z++){string g=av[z];array<int,1050>index{};for(int si=0;si<1050;si++)index[si]=si;sl={};q.clear();q.seekg(4+2*nf,ios::beg);read0(q,sl.data(),1050);ofstream neg(root+"/"+g+".reject",ios::binary);ifstream fi(root+"/"+g+".need",ios::binary);assert(fi);ofstream out(root+"/"+g+".keep",ios::binary);array<int8_t,127>d;int n=0,y=0;for(;fi.read((char*)&d,127);n++){bool ok=true;for(int s=0;s<1050;s++){State t{};for(int j=0;j<15;j++){int v=d[sl[s][j]];assert(v>=0&&v<=7);for(int k=0;k<v;k++)t.m[k]|=1<<j;}if(!solve(t,left)){ok=0;neg.write((char*)&n,4);neg.write((char*)&index[s],4);if(s){swap(sl[s/3],sl[s]);swap(index[s/3],index[s]);}break;}}if(ok){out.write((char*)&n,4);y++;}}cout<<"physical graph "<<g<<" designated actual responding rows all 1050 real 4D sections "<<n<<" -> "<<y<<endl;}}
~~~~~~


<a id="item-8f9594051d81"></a>

### astra_max_plane/seven19_response_local_independent.cpp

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
using D6=array<int,6>;vector<array<int,3>>tt;bool six(D6 d){if(!d[0])return true;for(auto [a,b,c]:tt){if((d[3]&~a)||(d[4]&~b)||(d[5]&~c))continue;int r[3];for(int j=0;j<3;j++)r[j]=(d[j]&~a)|(d[j+1]&a&~b)|(d[j+2]&b&~c)|(d[j+3]&c);if(three(r[0],r[1],r[2]))return true;}return false;}
bool four7(array<int,4> d){if(!d[0])return true;int j=3;while(!d[j])j--;int target=mark(d[j],d[3]);for(int a:by[d[3]|target])if(three((d[0]&~a)|(d[1]&a),(d[1]&~a)|(d[2]&a),(d[2]&~a)|(d[3]&a)))return true;return false;}
bool seven7(array<int,7> d){if(!d[0])return true;for(auto [a,b,c]:tt){if((d[4]&~a)||(d[5]&~b)||(d[6]&~c))continue;array<int,4>r;for(int j=0;j<4;j++)r[j]=(d[j]&~a)|(d[j+1]&a&~b)|(d[j+2]&b&~c)|(d[j+3]&c);if(four7(r))return true;}return false;}
int main(int ac,char**av){string dir=av[1];int L=atoi(av[2]);assert(L>=2&&L<=7);ifstream f(dir+"/local4.dat",ios::binary);int n;rd(f,&n,1);vector<uint16_t>h(n);rd(f,h.data(),n);for(int m:h)for(int s=m;;s=(s-1)&m){by[s].push_back(m);if(!s)break;}array<S,1050>sl;rd(f,sl.data(),1050);array<int,5>pp{0,1,2,3,4};do{array<int,15>x;for(int m=1;m<16;m++){int y=0;for(int i=0;i<4;i++)if(m>>i&1)y|=1<<pp[i];x[m-1]=min(y,31^y)-1;}perm.push_back(x);}while(next_permutation(pp.begin(),pp.end()));for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++){int a=h[i],b=h[j],c=h[k];tt.push_back({a|b|c,(a&b)|(a&c)|(b&c),a&b&c});}for(int z=3;z<ac;z++){string g=av[z];ifstream rows(dir+"/"+g+".need",ios::binary),no(dir+"/"+g+".reject",ios::binary),yes(dir+"/"+g+".keep",ios::binary);assert(rows&&no&&yes);vector<T>d;T v;while(rows.read((char*)&v,127))d.push_back(v);set<int>all;for(int i=0;i<d.size();i++)all.insert(i);int y=0,nn=0;for(int i;yes.read((char*)&i,4);){assert(all.erase(i));y++;}for(int i;no.read((char*)&i,4);){int s;rd(no,&s,1);assert(all.erase(i)&&s>=0&&s<1050);array<int,7> bb{};D6 b{};for(int j=0;j<15;j++){int at=d[i][sl[s][j]];assert(at<=7&&at>=0);for(int q=0;q<at;q++)bb[q]|=1<<j;}copy_n(bb.begin(),6,b.begin());if(L==7){assert(!seven7(bb));}else if(L==6){assert(!six(b));}else if(L==5){W w{};copy_n(b.begin(),5,w.begin());assert(!b[5]&&!five(w));}else if(L==4){bool ok=0;for(int a:h)for(int cc:h){int hm=a&cc,he=a|cc;if((b[3]&~hm)||(b[2]&~he))continue;int x=(b[0]&~he)|(b[1]&he&~hm)|(b[2]&hm),y=(b[1]&~he)|(b[2]&he&~hm)|(b[3]&hm);if(two(x,y))ok=1;}assert(!ok);}else if(L==3){assert(!three(b[0],b[1],b[2]));}else{assert(!two(b[0],b[1]));}nn++;}assert(all.empty());cout<<"independent actual 2+3 or 3+3 split graph "<<g<<" local contradictions "<<nn<<" passed onwards "<<y<<endl;}}

~~~~~~


<a id="item-acd9f67ba00d"></a>

### astra_max_plane/seven19_response_minimal.py

~~~~~~py
"""Minimal common responder subcover: for full doubly-responding list M, at least (3-d_e(M))_+ private single suppliers are guaranteed at fold e. A branch is automatically impossible whenever those guaranteed singles and some subset T of M pay for all 5 folds in at most s rows already rigorously excluded."""
from itertools import combinations
from pathlib import Path
from collections import Counter
from seven19_trigger_sources import gen,E
import sys
def floor(g):
 H,V=gen([e for i,e in enumerate(E)if g>>i&1]);du=[v for h,(v,a)in sorted(V.items())if sum(i>=0 for i in v)==2];masks=[sum(1<<i for i,v in enumerate(du)if v[e]>=0)for e in range(5)];out={}
 for M in range(1,1<<len(du)):
  d=[(M&w).bit_count()for w in masks];sing=[max(0,3-a)for a in d];best=15
  T=M
  while T:
   rr=[max(0,3-(T&w).bit_count())for w in masks]
   if all(a<=b for a,b in zip(rr,sing)):best=min(best,T.bit_count()+sum(rr))
   T=(T-1)&M
  out[M]=best
 return out
if __name__=='__main__':
 from seven19_response_hull import data
 g=int(sys.argv[1]);*_,rr=data(g);F=floor(g);cc=Counter();wc=Counter()
 for m,ds,igs,L,w in rr:cc[14-L,F[m]]+=1;wc[14-L,F[m]]+=w
 print('raw designated size vs min guaranteed conditional responder-cardinality (orbits,labelled)',[(p,cc[p],wc[p])for p in sorted(cc)])

~~~~~~


<a id="item-5236972cb0d4"></a>

### astra_max_plane/seven19_response_minimal_terminal.py

~~~~~~py
"""Read independent integer all-M price residue, reconstruct five real geometric triggers, check minimality of a potential chosen subcover using only deletion of one double. This check uses no budget-search LP. All selected singleton triggers must exactly pay a deficient fold, and a selected double must touch some final degree 3."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
def check(inp,rows,lower,verbose=True):
 lines=Path(inp).read_text().splitlines();g,L,n,na,*old=map(int,lines[0].split());r=[tuple(map(int,l.split()))for l in lines[2:2+n]];du=[v[2:]for v in r if sum(w>=0 for w in v[2:])==2];E=list(combinations(range(8),2));G=[q for j,q in enumerate(E)if g>>j&1];masks=[sum(1<<j for j,v in enumerate(du)if v[e]>=0)for e in range(5)];q=Counter();lab=Counter();bad=[]
 for row in Path(rows).read_text().splitlines():
  m,l,w=map(int,row.split());d=[(m&t).bit_count()for t in masks];B=m.bit_count()+sum(max(0,3-x)for x in d);assert B==14-l
  essential=all(any(d[i]<=3 for i,h in enumerate(v)if h>=0)for j,v in enumerate(du)if m>>j&1)
  q[B,essential]+=1;lab[B,essential]+=w
  if B>=lower and essential:bad.append((m,B,w))
 if verbose:print('outstanding by (chosen source count—all selected double trigger rows necessary?):',sorted(q.items()),'still possible minimal support at least',lower,bad,flush=True)
 return bad,q,lab
if __name__=='__main__':check(sys.argv[1],sys.argv[2],int(sys.argv[3]))

~~~~~~


<a id="item-a6e4f2f1e8c0"></a>

### astra_max_plane/seven19_response_price_cone.py

~~~~~~py
"""Integer conservative cone for combined capacity prices. Maximize the weighted sum ON EACH SAME candidate bundle instead of summing separate maxima. Gamma of a rounded-down convex combination is rigorously bounded by the same weighted sum of the original integer per-sheet capacities; independent cold validator re-prices on original eight-million-row atlas."""
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import linprog
from seven19_response_hull import data
def go(r,base):
 g=186679296;H,X,D,gps,rs=data(g);f=Path(base);P=np.loadtxt(f,skiprows=1,dtype=np.int64);ga=np.loadtxt(str(f)+'.caps',dtype=np.int64).reshape(-1);assert len(P)==len(ga);dom={m for m,L,w in np.loadtxt(str(f)+'.remaining',dtype=np.int64).reshape(-1,3)if L<=4};rs=[z for z in rs if z[0]in dom];out=r/f'cone-{g}';out.mkdir(exist_ok=True);xx=X@P.T;dx=D@P.T;newqs=[];ctr=0;open=[]
 # the discrete whole-family maximum of a combined price; propagate any strictly verified improvement to all remaining M.
 def ptest(y,ub):
  v=X@y;G=np.array([0 if not k else int(v[h].sum(axis=1).max())if len(h)else -10**12 for k,h in gps]);rhs=D@y;got=set()
  for m,c,igs,k,w in rs:
   if m not in dom:continue
   if rhs-v[c].sum()-G[igs].sum()>k*ub:got.add(m)
  dom.difference_update(got);return len(got)
 for m,c,igs,k,sz in rs:
  if m not in dom:continue
  # iterate separation within a finite list of pre-valued whole bundles. A positive surrogate objective is never reported unless the exported integer price works.
  dr=dx-xx[c].sum(axis=0)-k*ga;counts=[gps[i][0] for i in igs];act=[{0}for i in igs];wts=[xx[gps[i][1]].sum(axis=1)if gps[i][0]else np.zeros((1,len(P)),'i8')for i in igs];success=False
  for turn in range(80):
   bl=[]
   for j in range(5):
    if not counts[j]:continue
    t=wts[j][list(act[j])];gg=np.zeros((len(t),5));gg[:,j]=-1;bl.append(np.c_[t/200000,gg])
   if not bl:zz=np.zeros(len(P));zz[np.argmax(dr)]=1;theta=np.zeros(5)
   else:
    bb=np.vstack(bl);o=linprog(np.r_[-dr/200000,[int(s>0)for s in counts]],A_ub=bb,b_ub=np.zeros(len(bb)),A_eq=[np.r_[np.ones(len(P)),np.zeros(5)]],b_eq=[1],bounds=(0,None),method='highs-ds');assert o.success
    if o.fun>=-1e-9:break
    zz=o.x[:len(P)];theta=o.x[len(P):]
   a=np.maximum(0,np.rint(zz*1000000)).astype('i8');sm=a.sum();y=(a@P*4//sm).astype('i8');ub=int((a@ga)*4//sm)
   ng=ptest(y,ub)
   if ng:
    dest=out/f'p{len(list(out.glob("p*.json"))):05d}.json';dest.write_text(json.dumps(y.tolist(),separators=(',',':')));ctr+=1
   if m not in dom:success=True;break
   changed=False
   for j,ts in enumerate(wts):
    if not counts[j]:continue
    ww=ts@zz/200000;ids=np.flatnonzero(ww>theta[j]+1e-8);ch=[int(s)for s in ids[np.argsort(-ww[ids])[:22]]if int(s)not in act[j]]
    if ch:act[j].update(ch);changed=True
   if not changed:break
  if not success:open.append(m)
  if len(open)%30==0 and not success or success and ctr%30==0:print('joint price-cone',m,success,'still',len(dom),'new',ctr,flush=True)
 print('pure positive-capacity cone complete from',len(rs),'to',len(dom),'extra integer prices',ctr,flush=True);(out/'remaining').write_text('\n'.join(map(str,sorted(dom))))
if __name__=='__main__':go(Path(sys.argv[1]),sys.argv[2])

~~~~~~


<a id="item-34fa8de83dbc"></a>

### astra_max_plane/seven19_response_price_pack.py

~~~~~~py
from pathlib import Path
import json,sys
def pack(path,dirs):
 out=Path(path);qs={}
 for folder in map(Path,dirs):
  for f in sorted(folder.glob('p*.json')):
   p=json.loads(f.read_text());q=tuple(p)
   if len(q)!=137 or not all(type(v)==int and v>=0 for v in q):continue
   qs[q]=None
 out.write_text(str(len(qs))+'\n'+''.join(' '.join(map(str,q))+'\n'for q in qs));print('immutable price snapshot',len(qs),flush=True)
if __name__=='__main__':pack(sys.argv[1],sys.argv[2:])

~~~~~~


<a id="item-34b5065f209e"></a>

### astra_max_plane/seven19_response_price_verify.cpp

~~~~~~cpp
// Entirely integer cold evaluator. Geometric roles are reobtained from real 127-point masks. Checks exact raw 7D support of proposed integer prices. Optional mode verifies all candidate residuals without any optimization.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <climits>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <set>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
using namespace std;using U=uint64_t;using B=array<U,2>;using F=array<int,137>;using V=array<int,5>;using Ed=array<int,2>;using Mis=array<unsigned char,3>;struct __attribute__((packed)) Raw{U lo,hi;uint16_t fl;};int pc(int v){return __builtin_popcount((unsigned)v);}int pp(B a,B b){return __builtin_popcountll(a[0]&b[0])+__builtin_popcountll(a[1]&b[1]);}bool hit(B d,int s){return d[s/64]>>(s%64)&1;}void add(B&d,int s){d[s/64]|=U(1)<<(s%64);}vector<int>tr;bool valid(int m){for(int t:tr)if((t&m)==t)return false;return true;}
struct Req{int r,e;vector<Mis>G;};struct Rec{int mask;vector<int>ds;array<int,5>group;int free,weight,min,nz=1;};
int main(int ac,char**av){assert(ac>=4);ifstream f(av[1]);int g,L,N,na;V old;f>>g>>L>>N>>na;for(int&v:old)f>>v;F D0{};for(int i=0;i<127;i++)f>>D0[i];vector<Ed>E,G,E7;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){if(g>>E.size()&1)G.push_back({i,j});E.push_back({i,j});if(j<7)E7.push_back({i,j});}assert(G.size()==5);vector<B>cube;vector<array<B,21>>cuts;for(auto[a,b]:G){B bl{};vector<int>w;for(int l=0;l<8;l++)if(l!=a&&l!=b)w.push_back(l);w.push_back(a);array<B,21>cc{};for(int s=1;s<128;s++)if(!((s>>a^s>>b)&1)){add(bl,s);for(int j=0;j<21;j++)if((s>>w[E7[j][0]]^s>>w[E7[j][1]])&1)add(cc[j],s);}cube.push_back(bl);cuts.push_back(cc);}
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)cube.push_back({cube[i][0]&cube[j][0],cube[i][1]&cube[j][1]});for(int j=0;j<10;j++)D0[127+j]=4;for(int s=1;s<128;s++){int ne=0;for(auto[a,b]:G)ne+=(s>>a^s>>b)&1;assert(D0[s-1]==7-ne);}vector<F>X(N);vector<V>v(N);vector<int>du;vector<vector<int>>si(5);for(int i=0;i<N;i++){B h;f>>h[0]>>h[1];int cnt=0,e=-1;for(int z=0;z<5;z++){f>>v[i][z];B b={h[0]&cube[z][0],h[1]&cube[z][1]};int id=find(cuts[z].begin(),cuts[z].end(),b)-cuts[z].begin();if(id==21)id=-1;assert(id==v[i][z]);if(id>=0)cnt++,e=z;}if(cnt==1)si[e].push_back(i);else assert(cnt==2),du.push_back(i);for(int s=1;s<128;s++)X[i][s-1]=hit(h,s);for(int s=0;s<10;s++)X[i][127+s]=pp(h,cube[s+5])==16;}
 vector<vector<int>>p(na,vector<int>(N));for(auto&pm:p)for(int&u:pm)f>>u;int ee[7][7];for(int i=0;i<21;i++)ee[E7[i][0]][E7[i][1]]=i;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)tr.push_back(1<<ee[i][j]|1<<ee[i][k]|1<<ee[j][k]);vector<Req>rules;map<array<int,3>,int>idx;auto rule=[&](int e,int m,int r){array<int,3>q{e,m,r};auto it=idx.find(q);if(it!=idx.end())return it->second;int s=rules.size();idx[q]=s;Req rr{r,e,{}};int at=0;for(int i:si[e])at|=1<<v[i][e];at&=~m;if(!r)rr.G.push_back({21,21,21});else for(int i=0;i<21;i++)if(at>>i&1)for(int j=r>=2?i+1:21;j<(r>=2?21:22);j++)if(j==21||at>>j&1)for(int k=r==3?j+1:21;k<(r==3?21:22);k++)if(k==21||at>>k&1){int b=m|(1<<i);if(j<21)b|=1<<j;if(k<21)b|=1<<k;if(valid(b))rr.G.push_back({(unsigned char)i,(unsigned char)j,(unsigned char)k});}rules.push_back(rr);return s;};
 vector<Rec>A;vector<vector<int>>dps(na,vector<int>(du.size()));for(int i=0;i<na;i++)for(int j=0;j<du.size();j++){int u=find(du.begin(),du.end(),p[i][du[j]])-du.begin();assert(u<du.size());dps[i][j]=u;}int total=0,pre=0;for(int mu=1;mu<1<<du.size();mu++){int ct=pc(mu);if(ct>14)continue;set<int>orb;for(auto &pm:dps){int m=0;for(int u=mu;u;u&=u-1)m|=1<<pm[__builtin_ctz(u)];orb.insert(m);}if(*orb.begin()!=mu)continue;Rec a{};a.nz=1;a.mask=mu;a.weight=orb.size();V m=old;bool ok=1;for(int b=mu;b;b&=b-1){int j=du[__builtin_ctz(b)];a.ds.push_back(j);for(int e=0;e<5;e++)if(v[j][e]>=0){int h=1<<v[j][e];if(m[e]&h)ok=0;m[e]|=h;}}if(!ok||any_of(m.begin(),m.end(),[](int x){return !valid(x);}))continue;a.free=14-ct;V rr;for(int e=0;e<5;e++)a.free-=rr[e]=max(7-pc(m[e]),0);if(a.free<0)continue;total+=a.weight;for(int e=0;e<5;e++){a.group[e]=rule(e,m[e],rr[e]);if(rules[a.group[e]].G.empty())ok=0;}if(!ok){pre+=a.weight;continue;}A.push_back(a);}
 string geo=av[2];int n=-1;Raw*Z=nullptr;ifstream surrogate;
 if(geo.size()&&geo[0]=='@'){surrogate.open(geo.substr(1));assert(surrogate);}else { int fd=open(av[2],O_RDONLY);struct stat st;assert(fd>=0&&!fstat(fd,&st)&&st.st_size%18==0);n=st.st_size/18;Z=(Raw*)mmap(0,st.st_size,PROT_READ,MAP_PRIVATE,fd,0);assert(Z!=MAP_FAILED);for(int i=0;i<n;i++){B h{Z[i].lo,Z[i].hi};unsigned u=0;for(int j=0;j<10;j++){int w=pp(h,cube[5+j]);assert(w>0&&w<=16);if(w==16)u|=1<<j;}assert(u==Z[i].fl);} }
 vector<F>Q;vector<int>live;vector<int>orig;int left=-1;if(ac>=7){string d=av[4],pref=av[5];left=atoi(av[6]);int K=14-left;ifstream keys(d+"/"+pref+".key",ios::binary),ids(d+"/"+pref+".keep",ios::binary),dr(d+"/"+pref+".need",ios::binary);assert(keys&&ids&&dr);for(int id;ids.read((char*)&id,4);){F q=D0;vector<int>js(K);keys.seekg((int64_t)K*4*id);keys.read((char*)js.data(),K*4);assert(keys);set<int>distinct(js.begin(),js.end());assert(distinct.size()==K);for(int j:js)for(int t=0;t<137;t++)q[t]-=X.at(j)[t];for(int&v:q)v=max(0,v);array<int8_t,127>z;dr.seekg((int64_t)127*id);dr.read((char*)z.data(),127);assert(dr);for(int s=0;s<127;s++)assert(z[s]==q[s]);Q.push_back(q);orig.push_back(id);live.push_back(1);}}
 string prf=av[3];ofstream caps;if(getenv("SEVEN_PRICE_CAPS"))caps.open(getenv("SEVEN_PRICE_CAPS"));ifstream pr(prf);int np;pr>>np;int mg=INT_MAX,closed=0;for(int k=0;k<np;k++){F y;for(auto&j:y){pr>>j;assert(j>=0&&j<2000000);}assert(pr);long long sumprice=0;for(int z:y)sumprice+=z;assert(sumprice<2000000);int lut[16][256]{},fb[1024]{};for(int a=0;a<16;a++)for(int b=1;b<256;b++){int s=a*8+__builtin_ctz(b);lut[a][b]=lut[a][b&(b-1)]+(s?y[s-1]:0);}for(int j=1;j<1024;j++)fb[j]=fb[j&(j-1)]+y[127+__builtin_ctz(j)];int ub=0;for(int i=0;i<n;i++){auto*b=(const unsigned char*)&Z[i];int w=fb[Z[i].fl];for(int j=0;j<16;j++)w+=lut[j][b[j]];ub=max(ub,w);}if(!Z){surrogate>>ub;assert(surrogate&&ub>=0);}if(caps.is_open())caps<<ub<<"\n";auto dot=[&](const F&r){int v=0;for(int j=0;j<137;j++)v+=y[j]*r[j];return v;};
 if(left>=0){for(int j=0;j<Q.size();j++)if(live[j]){int v=dot(Q[j])-left*ub;if(v>0)live[j]=0,mg=min(v,mg),closed++;}continue;}
 int rhs=dot(D0);vector<int>ss;for(auto&w:X)ss.push_back(dot(w));int cost[5][22]{};for(int e=0;e<5;e++)for(int j:si[e])cost[e][v[j][e]]=max(cost[e][v[j][e]],ss[j]);vector<int>xm;for(auto&z:rules){int v=-100000000;for(auto [a,b,c]:z.G)v=max(v,cost[z.e][a]+cost[z.e][b]+cost[z.e][c]);xm.push_back(v);}for(auto&a:A)if(a.nz){int ub2=a.free*ub;for(int j:a.ds)ub2+=ss[j];for(int j:a.group)ub2+=xm[j];if(rhs>ub2)a.nz=0,mg=min(mg,rhs-ub2),closed++;}}
 if(left>=0){cout<<"COLD actual native same "<<left<<" sheets out "<<closed<<" / "<<Q.size()<<" raw "<<n<<" min strict positive gap "<<mg<<" remaining";for(int j=0;j<Q.size();j++)if(live[j])cout<<" "<<orig[j];cout<<endl;}else{int rem=0;for(auto&a:A)if(a.nz)rem+=a.weight;cout<<"COLD full graph "<<g<<" actual double masks "<<total<<" blocked single geometry "<<pre<<" raw planes "<<n<<" open canonical "<<int(A.size())-closed<<" of "<<A.size()<<" labelled "<<rem<<" min strict integer gap "<<mg<<endl;if(ac==5){ofstream o(av[4]);for(auto&a:A)if(a.nz)o<<a.mask<<" "<<a.free<<" "<<a.weight<<endl;}}}

~~~~~~


<a id="item-d2dbf7bbe896"></a>

### astra_max_plane/seven19_response_rank.cpp

~~~~~~cpp
// Physical sets of 14-L original responding sheets, split into doubly/singly responding sheets. Canonicalize the double subfamily first, all remaining singles under its stabilizer. Exactly L truly nonresponding sheets remain in this branch. Genuine three-cube local checks only, with all real masks.
#include <cstdint>
#include <cstdlib>
#include <array>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <cassert>
#include <string>
#include <numeric>
using namespace std;using U=uint64_t;using T=array<int,5>;using S=array<int,7>;int pc(int x){return __builtin_popcount((unsigned)x);}bool minimal=false;int N,L,K,na,nds;vector<array<int,5>>V;vector<array<unsigned char,127>>hits;vector<int>D,ix,inv,sel;vector<vector<int>>P,pa,sing;vector<int>du,tri,stab;T old;array<S,1701>sl;vector<unsigned char>bounds;ofstream fo,fk;long long all=0,orb=0,pass=0;array<int,8>powers;bool triadd(int m){for(int t:tri)if((t&m)==t)return false;return true;}
void check(){vector<int>s2(sel.begin()+nds,sel.end());sort(s2.begin(),s2.end());int nz=0;for(int a:stab){vector<int>v;for(int j:s2)v.push_back(P[a][j]);sort(v.begin(),v.end());if(v<s2)return;if(v==s2)nz++;}assert(nz&&na%nz==0);all+=na/nz;orb++;array<int8_t,127>d{};for(int j=0;j<127;j++){int v=D[j];for(int i:sel)v-=hits[i][j];if(v>L)return;d[j]=max(0,v);}for(int s=0;s<1701;s++){int v=0;for(int j=0;j<7;j++)v+=powers[j]*d[sl[s][j]];if(!bounds[v]){if(s)swap(sl[s],sl[s/3]);return;}}fo.write((char*)d.data(),127);vector<int>key=sel;sort(key.begin(),key.end());fk.write((char*)key.data(),key.size()*4);pass++;}
void subset(int e,int st,int left,T&m){if(e==5){if(!left)check();return;}int n0=pc(m[e])-4,need=max(0,3-n0);if(need>left)return;int mn=0;for(int i=e+1;i<5;i++)mn+=max(0,7-pc(m[i]));if(mn+need>left)return;if(!need){subset(e+1,0,left,m);if(minimal)return;}if(left<=mn)return;for(int z=st;z<sing[e].size();z++){int id=sing[e][z],b=1<<V[id][e];if(m[e]&b||!triadd(m[e]|b))continue;m[e]^=b;sel.push_back(id);subset(e,z+1,left-1,m);sel.pop_back();m[e]^=b;}}
int main(int ac,char**av){minimal=ac>2&&string(av[2])=="minimal";string p=av[1];ifstream f(p+"/input");int graph;f>>graph>>L>>N>>na;K=14-L;for(int&v:old)f>>v;D.resize(127);for(int&v:D)f>>v;V.resize(N);hits.resize(N);sing.resize(5);for(int i=0;i<N;i++){U a,b;f>>a>>b;int n=0,jj=-1;for(int j=0;j<5;j++){f>>V[i][j];if(V[i][j]>=0)n++,jj=j;}if(n==1)sing[jj].push_back(i);else{assert(n==2);du.push_back(i);}for(int s=1;s<128;s++)hits[i][s-1]=((s<64?a:b)>>(s%64))&1;}P.assign(na,vector<int>(N));for(auto &q:P)for(int&j:q)f>>j;pa.assign(na,vector<int>(du.size()));for(int i=0;i<na;i++)for(int j=0;j<du.size();j++){int ar=find(du.begin(),du.end(),P[i][du[j]])-du.begin();assert(ar<du.size());pa[i][j]=ar;}for(auto&s:sl)for(int&v:s)f>>v;assert(f);int ee[7][7],num=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ee[i][j]=num++;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)tri.push_back(1<<ee[i][j]|1<<ee[i][k]|1<<ee[j][k]);powers[0]=1;for(int j=1;j<8;j++)powers[j]=powers[j-1]*(L+1);bounds.resize(powers[7]);ifstream fb(p+"/qsub",ios::binary);fb.read((char*)bounds.data(),bounds.size());assert(fb);fo.open(p+"/x.need",ios::binary);fk.open(p+"/x.key",ios::binary);for(int mu=1;mu<(1<<du.size());mu++){int d=pc(mu);if(d<15-K||d>K)continue;bool can=1;stab.clear();for(int i=0;i<na;i++){int m=0;for(int b=mu;b;b&=b-1)m|=1<<pa[i][__builtin_ctz(b)];if(m<mu){can=0;break;}if(m==mu)stab.push_back(i);}if(!can)continue;sel.clear();T m=old;for(int b=mu;b;b&=b-1){int j=du[__builtin_ctz(b)];sel.push_back(j);for(int i=0;i<5;i++)if(V[j][i]>=0){int bit=1<<V[j][i];if(m[i]&bit)can=0;m[i]|=bit;}}if(!can||any_of(m.begin(),m.end(),[](int a){return !triadd(a);}))continue;if(minimal){int B=d;for(int i=0;i<5;i++)B+=max(0,7-pc(m[i]));if(B!=K)continue;bool bad=0;for(int j:sel){bool all=1;for(int e=0;e<5;e++)if(V[j][e]>=0&&pc(m[e])<=7)all=0;if(all)bad=1;}if(bad)continue;}nds=d;subset(0,0,K-d,m);}cout<<"complete "<<(minimal?"inclusion-minimal ":"")<<"concrete "<<K<<"-responding native sets for "<<graph<<" labelled "<<all<<" group reps "<<orb<<" pass all 1701 sections "<<pass<<endl;}

~~~~~~


<a id="item-cac8533922a0"></a>

### astra_max_plane/seven19_response_rank_early.cpp

~~~~~~cpp
// Physical sets of 14-L original responding sheets, split into doubly/singly responding sheets. Canonicalize the double subfamily first, all remaining singles under its stabilizer. The L unselected sheets are completely unrestricted, including further responders. Genuine three-cube local checks only, with all real masks.
#include <cstdint>
#include <cstdlib>
#include <array>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <cassert>
#include <string>
#include <numeric>
using namespace std;using U=uint64_t;using T=array<int,5>;using S=array<int,7>;int pc(int x){return __builtin_popcount((unsigned)x);}bool minimal=false,rev=false;int N,L,K,na,nds;vector<array<int,5>>V;vector<array<unsigned char,127>>hits;vector<int>D,ix,inv,sel;vector<vector<int>>P,pa,sing;vector<int>du,tri,stab;T old;array<S,1701>sl;vector<unsigned char>bounds;ofstream fo,fk;long long all=0,orb=0,pass=0;array<int,8>powers;bool triadd(int m){for(int t:tri)if((t&m)==t)return false;return true;}
array<int8_t,127>Rnow;array<vector<unsigned char>,8> extra;int pwAll[8][8]{};long long eliminated[8]{};int seenP[8]{};void apply(int j,int sign){for(int t=0;t<127;t++)Rnow[t]+=sign*(int)hits[j][t];}
bool partial(int n){if(n>7||extra[n].empty())return true;for(int t=0;t<127;t++)if(Rnow[t]>n){eliminated[n]++;return false;}for(int i=0;i<(rev?127:210);i++){auto&row=sl[i];int dollar=0;for(int j=0;j<7;j++)dollar+=pwAll[n][j]*max(0,(int)Rnow[row[j]]);if(!extra[n][dollar]){if(i)swap(sl[i],sl[i/(rev?2:3)]);eliminated[n]++;return false;}}return true;}
void check(){vector<int>s2(sel.begin()+nds,sel.end());sort(s2.begin(),s2.end());int nz=0;for(int a:stab){vector<int>v;for(int j:s2)v.push_back(P[a][j]);sort(v.begin(),v.end());if(v<s2)return;if(v==s2)nz++;}assert(nz&&na%nz==0);all+=na/nz;orb++;array<int8_t,127>d{};for(int j=0;j<127;j++){int v=Rnow[j];if(v>L)return;d[j]=max(0,v);}for(int s=0;s<1701;s++){int v=0;for(int j=0;j<7;j++)v+=powers[j]*d[sl[s][j]];if(!bounds[v]){if(s)swap(sl[s],sl[s/3]);return;}}fo.write((char*)d.data(),127);vector<int>key=sel;sort(key.begin(),key.end());fk.write((char*)key.data(),key.size()*4);pass++;}
void subset(int e,int st,int left,T&m){if(st>0&&left>0&&L+left<=7&&!partial(L+left))return;if(e==5){if(!left)check();return;}int n0=pc(m[e])-4,need=max(0,3-n0);if(need>left)return;int mn=0;for(int i=e+1;i<5;i++)mn+=max(0,7-pc(m[i]));if(mn+need>left)return;if(!need){subset(e+1,0,left,m);if(minimal)return;}if(left<=mn)return;for(int z=st;z<sing[e].size();z++){int id=sing[e][z],b=1<<V[id][e];if(m[e]&b||!triadd(m[e]|b))continue;m[e]^=b;sel.push_back(id);apply(id,-1);subset(e,z+1,left-1,m);apply(id,+1);sel.pop_back();m[e]^=b;}}
int main(int ac,char**av){minimal=ac>2&&string(av[2])=="minimal";rev=ac>3&&string(av[3])=="reverse";string p=av[1];ifstream f(p+"/input");int graph;f>>graph>>L>>N>>na;K=14-L;for(int&v:old)f>>v;D.resize(127);for(int&v:D)f>>v;V.resize(N);hits.resize(N);sing.resize(5);for(int i=0;i<N;i++){U a,b;f>>a>>b;int n=0,jj=-1;for(int j=0;j<5;j++){f>>V[i][j];if(V[i][j]>=0)n++,jj=j;}if(n==1)sing[jj].push_back(i);else{assert(n==2);du.push_back(i);}for(int s=1;s<128;s++)hits[i][s-1]=((s<64?a:b)>>(s%64))&1;}P.assign(na,vector<int>(N));for(auto &q:P)for(int&j:q)f>>j;pa.assign(na,vector<int>(du.size()));for(int i=0;i<na;i++)for(int j=0;j<du.size();j++){int ar=find(du.begin(),du.end(),P[i][du[j]])-du.begin();assert(ar<du.size());pa[i][j]=ar;}for(auto&s:sl)for(int&v:s)f>>v;assert(f);if(rev){reverse(sl.begin(),sl.end());for(auto &t:sing)reverse(t.begin(),t.end());}int ee[7][7],num=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ee[i][j]=num++;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)tri.push_back(1<<ee[i][j]|1<<ee[i][k]|1<<ee[j][k]);powers[0]=1;for(int j=1;j<8;j++)powers[j]=powers[j-1]*(L+1);bounds.resize(powers[7]);ifstream fb(p+"/qsub",ios::binary);fb.read((char*)bounds.data(),bounds.size());assert(fb);for(int n=L+1;n<=7;n++){pwAll[n][0]=1;for(int j=1;j<8;j++)pwAll[n][j]=pwAll[n][j-1]*(n+1);ifstream xf(p+"/q"+to_string(n),ios::binary);if(xf){extra[n].resize(pwAll[n][7]);xf.read((char*)extra[n].data(),extra[n].size());assert(xf);}}
fo.open(p+"/x.need",ios::binary);fk.open(p+"/x.key",ios::binary);for(int mu=1;mu<(1<<du.size());mu++){int d=pc(mu);if(d<15-K||d>K)continue;bool can=1;stab.clear();for(int i=0;i<na;i++){int m=0;for(int b=mu;b;b&=b-1)m|=1<<pa[i][__builtin_ctz(b)];if(m<mu){can=0;break;}if(m==mu)stab.push_back(i);}if(!can)continue;sel.clear();T m=old;for(int b=mu;b;b&=b-1){int j=du[__builtin_ctz(b)];sel.push_back(j);for(int i=0;i<5;i++)if(V[j][i]>=0){int bit=1<<V[j][i];if(m[i]&bit)can=0;m[i]|=bit;}}if(!can||any_of(m.begin(),m.end(),[](int a){return !triadd(a);}))continue;if(minimal){int B=d;for(int i=0;i<5;i++)B+=max(0,7-pc(m[i]));if(B!=K)continue;bool bad=0;for(int j:sel){bool all=1;for(int e=0;e<5;e++)if(V[j][e]>=0&&pc(m[e])<=7)all=0;if(all)bad=1;}if(bad)continue;}for(int j=0;j<127;j++)Rnow[j]=D[j];for(int j:sel)apply(j,-1);nds=d;subset(0,0,K-d,m);}cout<<"necessary prefix pruning";for(int z=0;z<8;z++)cout<<" "<<eliminated[z];cout<<"; partial-family descendant counts NOT INCLUDED in the following full-leaf tally. "<<endl;cout<<"pruned "<<(minimal?"inclusion-minimal ":"")<<"concrete "<<K<<"-responding native sets for "<<graph<<" labelled "<<all<<" group reps "<<orb<<" pass all 1701 sections "<<pass<<endl;}

~~~~~~


<a id="item-da610389747b"></a>

### astra_max_plane/seven19_response_rank_input.py

~~~~~~py
"""Input enumerates all physical single- and double-trigger source rows and the automorphisms of the entire fixed true-cut graph; does not assume symmetry of a cover."""
from pathlib import Path
from seven19_trigger_sources import gen,E
from seven19_eight_response import canonical_maps
from seven19_backbone_local import parts,faces
import numpy as np,sys
def go(path,g,left,cache=None):
 p=Path(path);p.mkdir(parents=True,exist_ok=True);edges=[q for i,q in enumerate(E)if g>>i&1];old,R=gen(edges);H=sorted(R);A=canonical_maps(edges,H);slices=[[min((x:=sum(b[i]for i in range(3)if s>>i&1)),255^x)-1 for s in range(1,8)]for b in parts(4)];s={0};f=faces();qs=[sum((left+1)**j for j in range(7)if M>>j&1)for M in f]
 if cache is not None and Path(cache).is_file():
  import os
  ref=Path(cache);assert ref.stat().st_size==(left+1)**7;os.link(ref,p/'qsub')
 else:
  for _ in range(left):s={a+b for a in s for b in qs}
  y=np.zeros((left+1)**7,'u1');y[list(s)]=1;v=y.reshape((left+1,)*7)
  for i in range(7):
   z=v.swapaxes(i,0)
   for k in range(left-1,-1,-1):z[k]|=z[k+1]
  y.tofile(p/'qsub')
  if cache is not None:
   import os
   os.link(p/'qsub',Path(cache))
 (p/'graph').write_text(str(g));(p/'left').write_text(str(left))
 with (p/'input').open('w')as f:
  print(g,left,len(H),len(A),*old,file=f)
  print(*[7-sum((s>>a^s>>b)&1 for a,b in edges)for s in range(1,128)],file=f)
  for h in H:print(h%(1<<64),h>>64,*R[h][0],file=f)
  for q in A:print(*q,file=f)
  for s in slices:print(*s,file=f)
if __name__=='__main__':go(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))

~~~~~~


<a id="item-3b050473e07c"></a>

### astra_max_plane/seven19_response_subcover_replay.py

~~~~~~py
"""Cold end-to-end proof for the all-four-graphs 8-row obstruction and the all-four-graphs 9-row obstruction. Does not require a floating solver or its results. The sole stored proof inputs are actual previous catalogues and 10+22+11 integer nonnegative price vectors. Always use a fresh output directory. Optional second argument = verified 1490-normal file by seven19_triple_loss_input; optional third = directory containing any pre-generated graph .raw needed for the independent integer geometry/price recheck."""
from pathlib import Path
import sys,os,subprocess,numpy as np
from seven19_eight_response import make
from seven19_response_rank_input import go as rank_input
from seven19_trigger_breakpoints import test as breakpoints
from seven19_eight_native import setup
P=Path(__file__).resolve().parent;C=P/'certificate_examples';graph=[186679296,220266496,57671680,178388992]
def run(dd,base=None,rawdir=None):
 z=Path(dd).resolve();z.mkdir(parents=True,exist_ok=True);assert not (z/'input').exists();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def cm(a):
  p=subprocess.run(list(map(str,a)),cwd=z,env=env,check=True,stdout=subprocess.PIPE,text=True);print(p.stdout,end='',flush=True);return p.stdout
 def exe(n,s):
  x=z/n;cm(['c++','-O2','-std=c++17',P/s,'-o',x]);return x
 if base is None:
  from seven19_five_graph_replay import run as allfreq
  from seven19_triple_loss_input import run as normalize
  allfreq(z,[]);base=z/'normals.in';normalize('P',z/'walsh-q',z/'p5spectra',base)
 else:base=Path(base).resolve()
 if rawdir:rawdir=Path(rawdir).resolve()
 local=exe('real-local','seven19_response_local.cpp');alt=exe('real-other','seven19_response_local_independent.cpp');rk=exe('subrank','seven19_response_rank.cpp');orig=exe('native','seven19_eight_native.cpp');check=exe('verify','seven19_response_price_verify.cpp');lo=z/'eight';lo.mkdir();cm([sys.executable,P/'seven19_fourfold_local.py',lo]);make(lo,graph)
 for g,n,u,v in zip(graph,[480,0,28350,28896],[120,0,499,2048],[16,0,22,230]):
  ri=z/f'r8-{g}';rank_input(ri,g,6);breakpoints(g,ri/'input');t=cm([rk,ri]);assert f'labelled {n} group reps {u} pass all 1701 sections {v}'in t;assert (lo/f'{g}.need').stat().st_size==127*v
 cm([local,lo,6,*graph]);out=cm([alt,lo,6,*graph]);assert all(f'{g} local contradictions {v} passed onwards {w}'in out for g,v,w in zip(graph,[16,0,22,220],[0,0,0,10]))
 def terminal(g,where,pref,left,source,price,expect):
  atlas=(rawdir/f'{g}.raw') if rawdir and(rawdir/f'{g}.raw').exists()else z/f'{g}.raw'
  own=atlas.parent==z and not atlas.exists()
  if own:setup(z,g,base);cm([orig,z/f'{g}.native-in',atlas])
  out=cm([check,source,atlas,C/price,where,pref,left]);assert expect in out
  if own:atlas.unlink() # only this reconstruction, after full exact validation
 terminal(178388992,lo,'178388992',6,z/'r8-178388992/input','seven19_double_star_eight10.txt','10 / 10 raw 8811845 min strict positive gap 1513')
 for g,n,nb,n3,n4 in [(186679296,793848,200172,1677,22),(220266496,2357352,202248,665,0),(57671680,24157665,403874,328,0),(178388992,17503728,1113897,2232,12)]:
  ri=z/f'nine-{g}';rank_input(ri,g,5);breakpoints(g,ri/'input');t=cm([rk,ri]);assert f'labelled {n} group reps {nb} pass all 1701 sections {n3}'in t;cm([sys.executable,P/'seven19_fourfold_local.py',ri]);cm([local,ri,5,'x']);t=cm([alt,ri,5,'x']);assert f'local contradictions {n3-n4} passed onwards {n4}'in t
  if g==186679296:terminal(g,ri,'x',5,ri/'input','seven19_arm311_nine22.txt','22 / 22 raw 8793608 min strict positive gap 799')
  if g==178388992:terminal(g,ri,'x',5,ri/'input','seven19_double_star_nine11.txt','12 / 12 raw 8811845 min strict positive gap 1108')
 print('PASS: every possible five-cut graph needs >=10 original responding sheets, and no nine original noncuts can supply the five real quotient demands jointly. No global seven-dimensional exact covering number was inferred.',flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-dd7f6df9799b"></a>

### astra_max_plane/seven19_response_terminal.py

~~~~~~py
"""Given specific actual seven-dimensional supporting H rows, certify that the SAME k remaining original sheets cannot meet native point and double-fold cut supplies. For safety all generic rows may become singles or doubles on enlargement; this stronger problem does not assume the original solution was maximized or had exactly the nominated H responders."""
from pathlib import Path
import numpy as np,sys,json
from seven19_response_hull import Native
from seven19_eight_native import setup
from seven19_warm import Primal
from seven19_trigger_sources import gen,E

def run(rd,g,dr,L,base,check=False):
 S2=setup(rd,g,base);H=sorted(gen([q for j,q in enumerate(E)if g>>j&1])[1]);pf=str(g) if(rd==dr)else'x';K=14-L;x=np.fromfile(dr/f'{pf}.need','i1').reshape(-1,127);key=np.fromfile(dr/f'{pf}.key','<i4').reshape(-1,K);a=np.fromfile(dr/f'{pf}.keep','<i4');name=dr/f'{pf}.warm-certificate.json';prices=list(json.loads(name.read_text())) if name.exists()else[];N=Native(rd,g,rd/'native.so');Q=[]
 for i in a:
  hs=[H[j]for j in key[i]]
  Q.append(np.r_[x[i],[max(0,4-sum((v&s).bit_count()==16 for v in hs))for s in S2]].astype('i4'))
 Q=np.array(Q);live=np.ones(len(Q),bool);gaps=[];mins=2**31
 def sup(y,save):
  nonlocal mins
  v=N.call(y);gap=Q@y-L*v;good=live&(gap>0);num=good.sum()
  if num:
   mins=min(mins,int(gap[good].min()));gaps.extend(zip(a[good].tolist(),gap[good].tolist()));live[good]=False
   if save:prices.append(y.tolist());name.write_text(json.dumps(prices,separators=(',',':')))
  return num
 for p in prices:sup(np.array(p,'i4'),False)
 print('INTEGER native cached',sum(~live),'of',len(a),'at',len(prices),'prices; atlas',N.nn,flush=True)
 if check:print('native physical remaining',a[live].tolist(),'smallest strict gap',mins,flush=True);return
 mdl=Primal(1);I=np.arange(0,N.nn,max(1,N.nn//1800),dtype=np.int32);used=set(I.tolist());mdl.cols(N.get(I))
 for k in np.flatnonzero(live):
  if not live[k]:continue
  mdl.change(Q[k],[L]);stopped='';nadd=0
  for j in range(450):
   v,z=mdl.solve()
   if v<=1e-8:stopped='positive fractionally';break
   y=np.maximum(0,np.rint(z[:137]*500000)).astype('i4');nadd+=sup(y,True)
   if not live[k]:stopped='strict integer';break
   add=np.array([int(u)for u,t in zip(N.ids,N.val)if t>z[-1]*500000-70 and u not in used],dtype='i4')
   if not len(add):stopped='no new row';break
   mdl.cols(N.get(add));used.update(add)
  print('target',int(a[k]),stopped,'iterations',j,'integer NO newly',nadd,'open remaining',int(sum(live)),'active',len(used),flush=True)
 print('original physical comprehensive endpoints',len(a),'integer NO',len(a)-int(sum(live)),'open',a[live].tolist(),'smallest strict gap',mins,'prices',len(prices),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]),sys.argv[5],len(sys.argv)>6)

~~~~~~


<a id="item-a83023fd06e6"></a>

### astra_max_plane/seven19_rowrigidity.py

~~~~~~py
"""Damaged-sheet rigidity through Hermite vanishing: every product of replacement affine forms has required vanishing multiplicity at deficient Boolean points. Nullity one pins the product and hence all factors over R."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product
from math import comb
from collections import Counter
import json,sys,numpy as np
P=Path(__file__).parent;M=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];d=6;X=[tuple((s>>j)&1 for j in range(d))for s in range(1,64)];I=np.array([[int(sum(a*b for a,b in zip(x,h['a']))==h['b'])for h in M]for x in X]);coverage=I.sum(axis=1);prime=251
def mon(n,k):
 if n==1:yield(k,);return
 for i in range(k+1):
  for z in mon(n-1,k-i):yield (i,)+z
def rk(A):
 a=A.copy();r=0
 for j in range(a.shape[1]):
  if r==a.shape[0]:break
  iw=np.flatnonzero(a[r:,j]);
  if not len(iw):continue
  s=r+iw[0];a[[r,s]]=a[[s,r]];p=a[r]*pow(int(a[r,j]),-1,prime)%prime;a[r+1:]=(a[r+1:]-np.outer(a[r+1:,j],p))%prime;r+=1
 return r
def main(K,out):
 E=[e for k in range(K+1)for e in mon(d,k)];rows=[];orders=[]
 for x in X:
  for k in range(K):
   for b in mon(d,k):
    row=[int(np.prod([comb(v,j) if v>=j and (v==j or t)else 0 for v,j,t in zip(e,b,x)]))%prime for e in E];rows.append(row);orders.append(k)
 B=np.array(rows,dtype=int);orders=np.array(orders);q=len(orders)//len(X);groups=Counter();bad=[]
 for subset in combinations(range(18),K):
  m=7-coverage+I[:,subset].sum(axis=1);mat=B[np.repeat(m,q)>orders];r=rk(mat);null=len(E)-r;groups[null]+=1
  if null>1:bad.append([list(subset),null])
 print('sheets',K,'bounds',sorted(groups.items()),flush=True);Path(out).write_text(json.dumps(bad,separators=(',',':'))+'\n')
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])

~~~~~~


<a id="item-54ec23a60803"></a>

### astra_max_plane/seven19_seed_fast_orbit.py

~~~~~~py
"""Find a rigorous original-point price for a residual seed on its point orbits. Actual ≥24-point planes included individually, smaller row counts are credited the best positions in EACH layer independently. No construction is discarded by these separate upper bounds."""
import numpy as np,json,sys
from pathlib import Path
from scipy.optimize import linprog
from seven19_full_axis_micro import high,low
from seven19_seed_price_replay import oracle,E,CUT
import itertools
def go(src,root,out,n=24):
 z=Path(src);t=json.loads((z/'spec.json').read_text());g=t['G'];k=t['K'];j=t['i'];obs=t['ob'];D=np.array(t['D']);L=t['L'];ln=(Path(root)/'input').read_text().splitlines();H=[int(q[0])+(int(q[1])<<64)for h in t['core']for q in[ln[2+h].split()]];gs=[v for i,v in enumerate(E)if g>>i&1];F=oracle([CUT[e]for e in gs]+H,gs);O=[sum(1<<p for p in b)for b in obs];idx=np.array([next(i for i,o in enumerate(O)if o>>s&1)for s in range(1,128)]);hx=high(n)-set(CUT.values());Y=np.array(list({tuple((v&o).bit_count()for o in O)for v in hx if all(v&f for f in F)}),'i4');K=len(D);X=Y[np.argsort(-Y.sum(axis=1))[:min(len(Y),2000)]];A=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i])for i in range(1,5)];S=low(n);seen=set();print('true high seed columns',len(Y),'orbits',len(D),flush=True)
 for z0 in range(100):
  X=np.unique(X,axis=0);r=linprog(np.r_[-D,L],np.c_[X,-np.ones(len(X))],np.zeros(len(X)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success;y=np.maximum(0,np.rint(r.x[:K]*2000000)).astype('i4');v=Y@y;goal=int(D@y);new=[];yy=y[idx];b=[a[np.argsort(-yy[a],kind='stable')]for a in A];Z=[]
  for c in S:
   ids=np.concatenate([sb[:u]for sb,u in zip(b,c)]);Z.append(np.bincount(idx[ids],minlength=K))
  Z=np.array(Z);w=Z@y;M=int(max(max(w),max(v)))
  if L*M<goal:
   Path(out).write_text(json.dumps(dict(g=g,K=k,i=j,H=list(map(str,H)),y=yy.tolist()),separators=(',',':')));print('PASS preliminary origin price',M,goal-L*M,flush=True);return
  if r.fun>=-1e-9:print('OPEN',r.fun,flush=True);return
  X=np.vstack([X,Y[np.argsort(-v)[:32]],Z[np.argsort(-w)[:12]]])
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-f8cb4d29adc2"></a>

### astra_max_plane/seven19_seed_price_column_gen.py

~~~~~~py
"""Matrix-free origin-price column generation around a known six-cut core. At most 96 true maximizing directions are saved per iteration; any negative result must pass the independent all-labelled replay. Empty fractional relaxation is not called a counterexample."""
import numpy as np,json,sys,subprocess
from pathlib import Path
from scipy.optimize import linprog
from seven19_full_axis_micro import high
from seven19_seed_price_replay import oracle,E,CUT
P=Path(__file__).resolve().parent
def go(src,root,out,steps=250):
 z=Path(src);t=json.loads((z/'spec.json').read_text());g=t['G'];k=t['K'];j=t['i'];obs=t['ob'];D=np.array(t['D']);L=t['L'];ln=(Path(root)/'input').read_text().splitlines();H=[int(q[0])+(int(q[1])<<64)for h in t['core']for q in[ln[2+h].split()]];gs=[v for i,v in enumerate(E)if g>>i&1];F=oracle([CUT[e]for e in gs]+H,gs);O=[sum(1<<p for p in b)for b in obs];idx=np.array([next(i for i,o in enumerate(O)if o>>s&1)for s in range(1,128)]);hx=high(24)-set(CUT.values());Y={tuple((v&o).bit_count()for o in O)for v in hx if all(v&f for f in F)};K=len(D);print('initial native profiles',len(Y),'stabilizer-point-orbits',K,flush=True)
 exe=z.parent/'pricing-oracle'; 
 if not exe.exists():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',exe],check=True)
 X=np.array(sorted(Y),'i4');X=X[np.argsort(-X.sum(axis=1))];active=X[:1000];logical=set();state=z/'pricing-active'
 if state.exists():logical|={tuple(map(int,l.split())) for l in state.read_text().splitlines()}
 for it in range(int(steps)):
  Z=np.array(list(logical),'i4');inp=active if not len(Z) else np.vstack([active,Z]);r=linprog(np.r_[-D,L],np.c_[inp,-np.ones(len(inp))],np.zeros(len(inp)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success
  if r.fun>=-1e-9:print('OPEN exact-price necessary linear envelope fractionally feasible',r.fun,flush=True);return
  y=np.maximum(0,np.rint(r.x[:K]*1000000)).astype('i4');yy=y[idx];goal=int(D@y);vs=X@y;mx=int(max(vs))
  if L*mx>=goal:
   for u in np.flatnonzero(vs>=goal/L)[np.argsort(-vs[np.flatnonzero(vs>=goal/L)])[:80]]:logical.add(tuple(map(int,X[u])))
   continue
  (z/'yp').write_text(' '.join(map(str,[L,goal,96,*yy]))+'\n');subprocess.run([exe,z/'in',z/'yp',z/'ym'],check=True)
  viol=[tuple(map(int,l.split()))for l in(z/'ym').read_text().splitlines()];print(it,'restricted gap',round(-r.fun,7),'actual tail',len(viol),flush=True)
  if not viol:
   Path(out).write_text(json.dumps(dict(g=g,K=k,i=j,H=list(map(str,H)),y=yy.tolist()),separators=(',',':')));print('global certified after second replay');return
  base=len(logical)
  for value,a,b in viol:
   v=a+(b<<64);logical.add(tuple((v&o).bit_count()for o in O))
  assert len(logical)>base;(z/'pricing-active').write_text(''.join(' '.join(map(str,l))+'\n' for l in sorted(logical)))
 print('budget reached',flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-e2bd36a7eec8"></a>

### astra_max_plane/seven19_seed_price_export.py

~~~~~~py
"""Compile a small exact original-coordinate certificate from a discovery run. Separate seven19_seed_price_replay.py does not read discovery outputs."""
from pathlib import Path
import json,numpy as np,sys
def go(orb,root,dst):
 o=Path(orb);t=json.loads((o/'spec.json').read_text());v=json.loads((o/'int.json').read_text());obs=t['ob'];Y=[0]*127
 for b,j in zip(obs,v['y']):
  for s in b:Y[s-1]=j
 k=t['K'];i=t['i'];g=t['G'];p=Path(root);ln=(p/'input').read_text().splitlines();h=[ln[2+j].split()for j in t['core']];H=[str(int(b[0])+(int(b[1])<<64))for b in h];Path(dst).write_text(json.dumps(dict(g=g,K=k,i=i,H=H,y=Y),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-4e8be4f8d98b"></a>

### astra_max_plane/seven19_seed_price_full.cpp

~~~~~~cpp
// Standalone exhaustive integer proof for a proposed ORIGINAL incidence price. No graph symmetry quotient, no LP, no profile projection. A sorted primitive multiset is visited in every distinct coordinate order unless independent four-layer cardinality majorization alone rules out the entire type.
#include <algorithm>
#include <cassert>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;using U=uint64_t;using Pair=array<U,2>;
int main(int ac,char**av){ifstream f(av[1]);int L,N,F;long long goal;f>>L>>goal>>N>>F;int y[128]{};for(int j=1;j<128;j++)f>>y[j];vector<Pair>ban(F);for(auto&b:ban)f>>b[0]>>b[1];array<vector<int>,4>ly;int pref[4][65]{};int cost[16][256]{};for(int i=1;i<128;i++){int k=__builtin_popcount((unsigned)i);ly[min(k,8-k)-1].push_back(y[i]);}for(int k=0;k<4;k++){sort(ly[k].rbegin(),ly[k].rend());for(int j=0;j<ly[k].size();j++)pref[k][j+1]=pref[k][j]+ly[k][j];}for(int b=0;b<16;b++)for(int m=1;m<256;m++)cost[b][m]=cost[b][m&(m-1)]+y[8*b+__builtin_ctz((unsigned)m)];long long scanned=0,valid=0,skip=0;int worst=0;
 for(int i=0;i<N;i++){array<int,8>a{};int d;f>>d;for(auto &u:a)f>>u;sort(a.begin(),a.end());int ss[128]{},q[4]{};for(int s=1;s<128;s++){ss[s]=ss[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(ss[s]==d){int n=__builtin_popcount((unsigned)s);q[min(n,8-n)-1]++;}}int high=0;for(int b=0;b<4;b++)high+=pref[b][q[b]];if(1LL*L*high<goal){skip++;continue;}
 do{scanned++; // Generate exactly the 3+4 block subset sums
  int lo[8]{},hi[16]{};for(int j=1;j<8;j++)lo[j]=lo[j&(j-1)]+a[__builtin_ctz((unsigned)j)];for(int j=1;j<16;j++)hi[j]=hi[j&(j-1)]+a[3+__builtin_ctz((unsigned)j)];Pair bb{};int w=0;
  for(int j=0;j<16;j++){unsigned m=0;for(int k=0;k<8;k++)if(lo[k]+hi[j]==d)m|=1u<<k;bb[j>>3]|=U(m)<<((j&7)*8);w+=cost[j][m];}
  if(1LL*w*L<goal)continue;bool reject=false;for(auto z:ban){if(!((z[0]&bb[0])|(z[1]&bb[1]))){reject=true;break;}}if(!reject){cerr<<"FAILED physical score "<<w<<" -> "<<L*w<<" >= "<<goal<<endl;return 1;}valid++;
 }while(next_permutation(a.begin(),a.end()));}assert(f);cout<<"all terminal 7D original traces PASS; "<<N<<" sorted types, "<<skip<<" types via true layer price, "<<scanned<<" full-labelled native rows explicitly evaluated, "<<valid<<" overprice real rows each excluded by certified contraction; target "<<goal<<endl;}

~~~~~~


<a id="item-2e43d20df1af"></a>

### astra_max_plane/seven19_seed_price_replay.py

~~~~~~py
"""Reconstruct all contraction exclusions from actual folded point sets, independently of the two-parameter incidence code, then check an integer terminal 7D price on every labelled direction using a 3+4 subset-sum scan."""
from pathlib import Path
from itertools import combinations
import json,sys,subprocess,os
P=Path(__file__).resolve().parent
E=list(combinations(range(8),2));cube=(1<<128)-2;CUT={e:sum(1<<s for s in range(1,128)if(s>>e[0]^s>>e[1])&1)for e in E}
def oracle(B,gs):
 F=set()
 for e in gs:
  diag=cube^CUT[e];F.add(diag);rep=[i for i in range(8)if i!=e[1]];cm={v:CUT[v]&diag for v in combinations(rep,2)};R=[h&diag for h in B];old={v for v,z in cm.items()if z in R};assert all(R.count(cm[v])==1 for v in old)
  for v,z in cm.items():
   if v in old or any(tuple(sorted((v[0],j)))in old and tuple(sorted((v[1],j)))in old for j in rep if j not in v):F.add(diag^z)
  for v in old:
   two=diag^cm[v];F.add(two);rem=[u for u in rep if u!=v[1]];masks={CUT[j]&two for j in combinations(rem,2)};assert len(masks)==15;assert sum(h&two==0 for h in B)==2
   t=[h&two for h in B]
   for z in masks:
    cnt=t.count(z);assert cnt<=2
    if cnt==2:F.add(two^z)
 return F
def replay(cert,dst,credit_goal=0):
 z=Path(dst);z.mkdir(exist_ok=True,parents=True);C=json.loads(Path(cert).read_text());g=C['g'];gs=[e for j,e in enumerate(E)if g>>j&1]
 H=[int(h)for h in C['H']];B=[CUT[e]for e in gs]+H;L=19-len(B);Y=C['y'];assert len(Y)==127 and min(Y)>=0 and max(Y)<=10000000
 goal=int(credit_goal)+sum(Y[i-1]*max(0,7-sum(h>>i&1 for h in B))for i in range(1,128));F=oracle(B,gs)
 rows=[tuple(map(int,l.split()[:9]))for l in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]];rows=[t for t in rows if t!=(1,0,0,0,0,0,0,1,1)]+[(2,0,0,0,0,0,1,1,2)];assert len(set(rows))==5235
 ip=z.parent/('replay-input-'+str(os.getpid()))
 with ip.open('w')as f:
  print(L,goal,len(rows),len(F),file=f);print(*Y,file=f)
  for v in F:print(v%2**64,v>>64,file=f)
  for r in rows:print(*r,file=f)
 exe=z.parent/'verify-7d-native-price'
 if not exe.is_file():subprocess.run(['c++','-O3','-march=native','-std=c++17',P/'seven19_seed_price_full.cpp','-o',exe],check=True)
 subprocess.run([exe,ip],check=True)
if __name__=='__main__':replay(*sys.argv[1:])

~~~~~~


<a id="item-262da17ec974"></a>

### astra_max_plane/seven19_seed_pricing_oracle.cpp

~~~~~~cpp
// On-demand exact geometric pricing: stream all real primitive types, on each majorize actual orbit weights by four-layer maxima, then evaluate every labelled arrangement up to its simultaneous core stabilizer. Emit only top violations; memory is bounded independently of the number of physical directions. Final independent validation uses a separate full-labelled no-symmetry program.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <tuple>
#include <vector>
using namespace std;using U=uint64_t;using B=array<U,2>;using A=array<int,8>;using T=tuple<int,U,U>;
int main(int ac,char**av){assert(ac==4);ifstream f(av[1]),yf(av[2]);ofstream o(av[3]);int nobs,np,nb,nt;f>>nobs>>np>>nb>>nt;int grp[128]{};for(int i=1;i<128;i++)f>>grp[i];vector<A>perm(np);for(auto&a:perm)for(int&i:a)f>>i;vector<B>F(nb);for(auto &a:F)f>>a[0]>>a[1];int L,goal,kmax;yf>>L>>goal>>kmax;int y[128]{};for(int i=1;i<128;i++)yf>>y[i];array<vector<int>,4>ly;int ps[4][65]{},cost[16][256]{};for(int j=1;j<128;j++){int q=__builtin_popcount((unsigned)j);ly[min(q,8-q)-1].push_back(y[j]);}for(int i=0;i<4;i++){sort(ly[i].rbegin(),ly[i].rend());for(int j=0;j<ly[i].size();j++)ps[i][j+1]=ps[i][j]+ly[i][j];}for(int i=0;i<16;i++)for(int m=1;m<256;m++)cost[i][m]=cost[i][m&(m-1)]+y[8*i+__builtin_ctz((unsigned)m)];set<T>top;unsigned long long visited=0;int ns=0,best=(goal-1)/L;
 for(int i=0;i<nt;i++){int d;A a;f>>d;for(int &j:a)f>>j;sort(a.begin(),a.end());int ss[128]{},ct[4]{};for(int s=1;s<128;s++){ss[s]=ss[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(ss[s]==d){int k=__builtin_popcount((unsigned)s);ct[min(k,8-k)-1]++;}}int sup=0;for(int j=0;j<4;j++)sup+=ps[j][ct[j]];if(sup<=(top.size()==kmax?get<0>(*top.begin()):((goal-1)/L)))continue;
 do{bool ok=true;for(auto&p:perm){int j=0;while(j<8&&a[j]==a[p[j]])j++;if(j<8&&a[p[j]]<a[j]){ok=false;break;}}if(!ok)continue;visited++;int svals[128]{};B h{};int val=0;array<unsigned char,16>bytes{};for(int s=1;s<128;s++){svals[s]=svals[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(svals[s]==d)bytes[s/8]|=1u<<((unsigned)s&7);}for(int k=0;k<16;k++){val+=cost[k][bytes[k]];h[k/8]|=U(bytes[k])<<(8*(k&7));}if(val*L<goal)continue;if(top.size()==kmax&&val<=get<0>(*top.begin()))continue;for(auto z:F)if(!((h[0]&z[0])|(h[1]&z[1]))){ok=false;break;}if(!ok)continue;top.emplace(val,h[0],h[1]);if(top.size()>kmax)top.erase(top.begin());}while(next_permutation(a.begin(),a.end()));}
 for(auto [c,a,b]:top)o<<c<<' '<<a<<' '<<b<<'\n';cerr<<" priced "<<visited<<" orientations to "<<top.size()<<" violations"<<'\n';}

~~~~~~


<a id="item-659fcabd8fe9"></a>

### astra_max_plane/seven19_seed_terminal_orbits.py

~~~~~~py
"""For two star cores in the seven-fold problem and arbitrary other single cores. Generate all physical 7D maximal real residue columns and wedges, compute invariant orbit counts, then find exact integer linear prices. Floating math is never trusted for an exclusion. Run with rootD K index destination."""
from pathlib import Path
import numpy as np,sys,subprocess,os,json
from itertools import permutations
from seven19_twofold_sources import E,cut
from seven19_joint_twofold_original import physical
from seven19_layers import signatures
from scipy.optimize import linprog
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
def go(d,k,i,z):
 d=Path(d);z=Path(z);z.mkdir(exist_ok=True,parents=True);k=int(k);i=int(i);g=int((d/'graph').read_text());ln=(d/'input').read_text().splitlines();n=int(ln[0].split()[2]);H=[int(x[0])+(int(x[1])<<64)for l in ln[2:2+n]for x in [l.split()]];keys=np.fromfile(d/'x.key','<i4').reshape(-1,k);S=[H[j]for j in keys[i]];G={e for j,e in enumerate(E)if g>>j&1};B=[cut(*e)for e in G]+S
 # Only monotone exclusions matter since no credit for positive first- or two-fold response is being used here.
 _,F,_,L=physical(g,S,export=True);defi=[max(0,7-sum(h>>s&1 for h in B))for s in range(1,128)];ref=set(S);A=[];V=[]
 for p in permutations(range(8)):
  if {tuple(sorted((p[x],p[y])))for x,y in G}!=G:continue
  m=[0]
  for j in range(7):m+= [t|1<<p[j]for t in m]
  m=[min(x,255^x)for x in m]
  if {sum(1<<m[s]for s in range(1,128)if h>>s&1)for h in S}!=ref:continue
  A.append(p);V.append(m)
 grp=sorted({tuple(sorted({m[s]for m in V}))for s in range(1,128)});idx={s:j for j,b in enumerate(grp)for s in b};D=np.array([sum(defi[s-1]for s in b)for b in grp]);T=sorted({t for rr in signatures().values()for t in rr});p=z/'in'
 with p.open('w')as f:
  print(len(D),len(A),len(F),len(T),file=f);print(*[idx[j]for j in range(1,128)],file=f)
  for a in A:print(*a,file=f)
  for h in sorted(F):print(h%2**64,h>>64,file=f)
  for t in T:print(*t,file=f)
 (z/'spec.json').write_text(json.dumps(dict(G=g,K=k,i=i,D=D.tolist(),L=L,core=keys[i].tolist(),ob=grp)))
 exe=z.parent/'seed-price-tool'; 
 if not exe.is_file():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_terminal_profiles.cpp','-o',exe],check=True)
 subprocess.run([exe,p,z/'raw'],check=True);Y=np.fromfile(z/'raw','u1').reshape(-1,len(D));order=np.argsort(-Y.sum(axis=1).astype('i4'));Y=Y[order];start=Y[:min(len(Y),2500)].astype('f8');c=np.r_[-D,L]
 for step in range(300):
  t=linprog(c,np.c_[start,-np.ones(len(start))],np.zeros(len(start)),A_eq=np.array([np.r_[np.ones(len(D)),0.]]),b_eq=[1.],bounds=(0,None),method='highs')
  assert t.success
  y=np.maximum(0,np.rint(t.x[:-1]*2000000)).astype('i4');v=Y@y;M=int(max(v));gap=int(D@y)-L*M
  if gap>0:print('original exact price',len(Y),D.tolist(),M,gap,flush=True);(z/'int.json').write_text(json.dumps(dict(D=D.tolist(),y=y.tolist(),M=M,gap=gap)));return
  if t.fun>=-1e-8:print('OPEN fractional scaled deficiency',t.fun,flush=True);return
  z0=np.argsort(-v)[:120];start=np.vstack([start,Y[z0]])
 print('BUDGET',flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-a3653d55bfd8"></a>

### astra_max_plane/seven19_seed_terminal_profiles.cpp

~~~~~~cpp
// Exact integral orbit-aggregate maximum for genuine 7D residual columns: enumerate all primitive sorted coefficient representatives of actual noncut maximal hyperplanes and the necessary common-end wedge. Never require an entire configuration to be symmetric.
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <set>
#include <cassert>
using namespace std;using U=uint64_t;using A=array<int,8>;using B=array<U,2>;int main(int n,char**v){ifstream f(v[1]);int no,na,nf,nt;f>>no>>na>>nf>>nt;array<int,128>ob{};for(int j=1;j<128;j++)f>>ob[j];vector<A>P(na);for(auto&a:P)for(int&i:a)f>>i;vector<B>F(nf);for(auto&a:F)f>>a[0]>>a[1];set<string>out;unsigned long long uniq=0,reps=0,allowed=0;
 for(int t=0;t<nt;t++){int d;A a;f>>d;for(int&i:a)f>>i;do{uniq++;bool ok=1;for(auto&p:P){for(int i=0;i<8;i++){int b=a[p[i]];if(a[i]==b)continue;if(b<a[i])ok=0;break;}if(!ok)break;}if(!ok)continue;reps++;B h{};int c[128]{};string ct(no,'\0');for(int j=1;j<128;j++){c[j]=c[j&(j-1)]+a[__builtin_ctz(j)];if(c[j]==d){h[j>>6]|=U(1)<<(j&63);ct[ob[j]]++;}}for(auto&y:F)if(!((h[0]&y[0])|(h[1]&y[1]))){ok=0;break;}if(!ok)continue;allowed++;out.insert(ct);}while(next_permutation(a.begin(),a.end()));}
 assert(f);ofstream o(v[2],ios::binary);for(auto&s:out)o.write(s.data(),no);cout<<uniq<<" original orientations "<<reps<<" under fixed-representative stabilizer, "<<allowed<<" pass all monotone exclusions, "<<out.size()<<" different residual point-orbit capacities"<<endl;}

~~~~~~


<a id="item-1a826f84adc0"></a>

### astra_max_plane/seven19_seven_bundles.py

~~~~~~py
"""Fully independent seven-direction complete-bundle decomposition. The proof-only control may save all surviving original physical source keys for independent orbit cross-binding. Each direction now only needs one new cut, total free originals originally twelve."""
from pathlib import Path
import subprocess,sys
P=Path(__file__).resolve().parent
def go(dst):
 p=Path(dst);p.mkdir(parents=True,exist_ok=True);s=(P/'seven19_bundle_exact.cpp').read_text();t=(P/'seven19_bundle_csp.hpp').read_text()
 for a,b in [('array<int,5>','array<int,7>'),('sing[5]','sing[7]'),('e<5','e<7'),('i<=5','i<=7'),('nodes[7]','nodes[8]'),('array<Bundle,5>','array<Bundle,7>'),('K=14-L','K=12-L'),('<15-K','<7-K'),('for(int m=1;','for(int m=0;'),('max(0,3-d[e])','max(0,1-d[e])'),('&&d[e]<=3','&&d[e]<=1')]:
  assert a in s;s=s.replace(a,b)
 s=s.replace('vector<int>chosen;','vector<int>chosen;ofstream full_sol;').replace('int G;ifstream f(d+', 'if(const char*x=getenv("EULER_BUNDLE_DUMP"))full_sol.open(x);int G;ifstream f(d+')
 t=t.replace('array<Dom,5>','array<Dom,7>').replace('array<Table,5>','array<Table,7>').replace('R mins[5]','R mins[7]').replace('if(at<0){hits++;return;}','if(at<0){hits++;if(full_sol.is_open()){auto chosen_all=chosen;for(int i=0;i<ng;i++){auto &bm=ds[i].a;int w=0;while(!bm[w])w++;for(int j:bb[order[i]].b[w*64+__builtin_ctzll(bm[w])].ids)if(j>=0)chosen_all.push_back(j);}sort(chosen_all.begin(),chosen_all.end());for(int b:chosen_all)full_sol<<b<<" ";full_sol<<"\\n";}return;}');(p/'solver.cpp').write_text(s);(p/'seven19_bundle_csp.hpp').write_text(t);subprocess.run(['c++','-std=c++17','-O2','-march=native','-I'+str(P),p/'solver.cpp','-o',p/'bundle'],check=True)
if __name__=='__main__':go(sys.argv[1])

~~~~~~


<a id="item-8b379acbb5da"></a>

### astra_max_plane/seven19_seven_responder_replay.py

~~~~~~py
"""Physical seven-cut branches: contract each of seven real edges. Six mandatory others already remain genuine in the 6D optimum; every direction needs one further real-cut source. Every row supplies at most two directions. In the two-fork degree-five tree, both end edges require exclusive single directions, so K>=5, while arbitrary inclusion-minimal systems have K<=7. Does not assume that any other source is maximal."""
from seven19_response_rank_input import go as build
from pathlib import Path
import os,sys,subprocess
P=Path(__file__).resolve().parent
def go(dst,g,lo=5,hi=7):
 p=Path(dst);p.mkdir(exist_ok=True,parents=True);g=int(g);alleged=[220333088,186781712];assert(g.bit_count()==7 and g in alleged and int(lo)>=5)
 s=(P/'seven19_response_rank_early.cpp').read_text()
 for a,b in [('array<int,5>','array<int,7>'),('e==5','e==7'),('i<5','i<7'),('j<5','j<7'),('e<5','e<7'),('sing.resize(5)','sing.resize(7)'),('K=14-L','K=12-L'),('d<15-K','d<7-K'),('int mu=1;mu<','int mu=0;mu<'),('pc(m[e])-4','pc(m[e])-6'),('max(0,3-n0)','max(0,1-n0)')]:
  assert a in s;s=s.replace(a,b)
 (p/'seven.cpp').write_text(s);subprocess.run(['c++','-O2','-std=c++17','-march=native',p/'seven.cpp','-o',p/'seven'],check=True)
 for k in range(int(lo),int(hi)+1):
  l=12-k;d=p/f'{g}-{k}';st=Path(os.environ['EULER_QSUB'])if 'EULER_QSUB'in os.environ else None;q=p/f'q{l}'
  if st and not q.exists() and(st/f'q{l}').exists():os.link(st/f'q{l}',q)
  if not(d/'input').exists():build(d,g,l,q)
  for n in range(l+1,8):
   if not(d/f'q{n}').exists()and(p/f'q{n}').exists():os.link(p/f'q{n}',d/f'q{n}')
  y=subprocess.check_output([p/'seven',d,'minimal'],text=True);(d/'count').write_text(y);print(y,flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-7d6f6a70f4ef"></a>

### astra_max_plane/seven19_shrink_seed_price.py

~~~~~~py
from pathlib import Path
import json,sys,numpy as np,math
def go(z,cert,new):
 z=Path(z);t=json.loads((z/'spec.json').read_text());w=np.array(json.loads((z/'int.json').read_text())['y']);C=json.loads(Path(cert).read_text());D=np.array(t['D']);L=t['L'];Y=np.fromfile(z/'raw','u1').reshape(-1,len(D))
 for n in range(1,500):
  y=np.maximum(0,np.rint(n*w/w.max())).astype('i4');v=Y@y;M=int(max(v));p=int(D@y);gap=p-L*M
  if gap>0:
   print('small certificate',n,'nonzero',sum(y>0),'demand',p,'cap',M,'gap',gap,y.tolist(),flush=True)
   out=[0]*127
   for b,j in zip(t['ob'],y):
    for s in b:out[s-1]=int(j)
   C['y']=out;Path(new).write_text(json.dumps(C,separators=(',',':')));return
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-03f1dd9c1d9a"></a>

### astra_max_plane/seven19_silence_price.py

~~~~~~py
"""A conditional original-root price: on designated cut edges forbid every MAXIMAL physical one-fold source.
An eight-cut system may be fully maximalized; for this normalization, actual branch silence is precisely the
absence of the listed (-1,1,1,1) maximal 48-point traces. Inclusion in one is the same as equality at maximality.
A feasibility inference is never made from an LP failing to separate.
"""
from pathlib import Path
from itertools import combinations
import sys,json,shutil
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import maskclass
def silent(g,W):
 G=[e for j,e in enumerate(E)if g>>j&1];assert len(G)==8;S=[e for j,e in enumerate(G)if W>>j&1];a=set()
 for n in range(8):
  for P in combinations([v for v in range(8)if v!=n],3):
   if not any(tuple(sorted((n,p)))in S for p in P):continue
   c=[0]*8;c[n]=-1
   for p in P:c[p]=1
   h=sum(1<<s for s in range(1,128)if sum(c[i]for i in range(7)if s>>i&1)==1);a.add(cube^h)
 return a
def go(mode,work,*jobs):
 import seven19_twofold_sparse_dual as D
 import seven19_grid_twofold_checker as C
 import seven19_seed_price_replay as R
 z=Path(work);z.mkdir(exist_ok=True,parents=True);p=z/'jobs';p.mkdir(exist_ok=True)
 if mode=='solve':H=D.high(24)-set(CUT.values());T=sorted({a for rr in D.signatures().values()for a in rr})
 for spec in jobs:
  g,w=[int(q,0)for q in spec.split(':')];s=z/(f'{g}-{w}.json');i=p/(f'{g}-{w}');F=silent(g,w)
  if mode=='solve':
   D.oracle=lambda B,G:oracle(B,G)|F
   if not s.exists() and D.once(g,[],i,H,T):shutil.copyfile(i/'cert',s)
   print('conditional normalized silent lower bound',g,w,s.is_file(),flush=True)
  else:
   G=[e for j,e in enumerate(E)if g>>j&1];Fs=set()
   from seven19_expand_twofold import extreme
   from seven19_grid_twofold_checker import maximal_sources
   for j,e in enumerate(G):
    if w>>j&1:Fs.update(cube^v for v in maximal_sources(cube^CUT[e]) if v not in CUT.values()and extreme(v))
   assert Fs==F
   C.oracle=R.oracle=lambda B,G:oracle(B,G)|Fs;C.check(s,z/'native'/str(g));print('PASS absent-source normalized branch',g,w,len(F),flush=True)
if __name__=='__main__':go(*sys.argv[1:])

~~~~~~


<a id="item-479d59000177"></a>

### astra_max_plane/seven19_silent_fold_capacity.py

~~~~~~py
"""Exact finite template proof of the universal twofold alphabet. Further optionally verify the theorem on labelled cut graphs."""
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
import numpy as np,sys
from seven19_expand_twofold import extreme
from seven19_grid_twofold_checker import blocks,maskclass,grid,X,CUT,E,cube
def forms(e,f):
 d=(cube^CUT[e])&(cube^CUT[f]);V=blocks(d);he=[v[0]for v in V];extra=[(i,p[0])for p in V for i in p[1:]];C={}
 for x,y in combinations(he,2):
  for pair in product(range(-4,5),repeat=2):
   c=[0]*8;c[x]+=2;c[y]+=2
   for (i,j),k in zip(extra,pair):c[i]+=k;c[j]-=k
   h=int.from_bytes(np.packbits(X@c==2,bitorder="little").tobytes(),'little')
   if h in CUT.values()or not extreme(h):continue
   if h in C:assert C[h]==tuple(c)
   C[h]=tuple(c)
 return Counter(tuple(sorted(a for a in c if a))for c in C.values())
def main(*graphs):
 dis=forms((0,1),(2,3));adj=forms((0,1),(1,2))
 print('in twice-normalization, two disjoint edges:',dict(dis));print('one three-label block:',dict(adj))
 forms0={(-4,-2,2,2,2,4),(-4,2,2,2,2),(-2,-2,2,2,4),(-2,-2,2,2,2,2),(-2,2,2,2),(-1,-1,1,1,2,2),(-1,1,1,1,2),(1,1,1,1)}
 assert set(dis)|set(adj)==forms0 and sum(dis.values())==201 and sum(adj.values())==135
 for g in graphs:
  g=int(g);G=[e for j,e in enumerate(E)if g>>j&1];D=[cube^CUT[e]for e in G];C=Counter()
  for u,v in combinations(D,2):
   f=u&v;ma=maskclass(f)
   for h in grid(f):
    if h not in CUT.values()and extreme(h)and all((h&d)not in maskclass(d)for d in D):C[h]+=1
  print('all silent maximal suppliers',g,'capacities',dict(sorted(Counter(C.values()).items())),flush=True);assert not C or max(C.values())<=6
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-3c568477c4aa"></a>

### astra_max_plane/seven19_six_base_neighbors.cpp

~~~~~~cpp
// Exact 1/2/3-neighborhood of known (6,7,18) realization. Must account for every labelled REAL maximal affine plane, not just integer units.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using R=array<int,8>;int base[18],h[64]{};vector<R>norms;vector<U>M;unordered_map<U,int>index_;U mask(R r){int x[64]{};U ret=0;for(int s=1;s<64;s++){x[s]=x[s&(s-1)]+r[1+__builtin_ctz((unsigned)s)];if(x[s]==r[0])ret|=1ull<<s;}return ret;}
int main(int ac,char**av){ifstream f(av[1]),bf(av[2]);int d,w;while(f>>d>>w){R r{d};for(int j=1;j<8;j++)f>>r[j];do{U m=mask(r);assert(!index_.count(m));index_[m]=M.size();M.push_back(m);norms.push_back(r);}while(next_permutation(r.begin()+1,r.end()));}assert(M.size()==223559);for(int i=0;i<18;i++){R r{1};for(int j=1;j<8;j++)bf>>r[j];U b=mask(r);base[i]=index_.at(b);for(int s=1;s<64;s++)h[s]+=(b>>s)&1;}assert(*min_element(h+1,h+64)==7);int k=atoi(av[3]);set<vector<int>>seen;int baseHits=0;long long work=0,open=0,total=0;int start=(ac>=5?atoi(av[4]):0),str=(ac>=6?atoi(av[5]):1);
auto output=[&](vector<int>const&sel,vector<int>const&add){vector<int>v=add;for(int i=0;i<18;i++)if(find(sel.begin(),sel.end(),i)==sel.end())v.push_back(base[i]);sort(v.begin(),v.end());if(!seen.insert(v).second)return;for(auto i:v){for(int a:norms[i])cout<<a<<' ';}cout<<'\n';};
for(int i=0;i<18;i++)for(int j=i+1;j<18;j++)for(int l=(k==2?-1:j+1);l<(k==2?0:18);l++){if(total++%str!=start)continue;vector<int>sel{i,j};if(l>=0)sel.push_back(l);U d1=0,d2=0,d3=0;for(int s=1;s<64;s++){int n=7-h[s];for(int a:sel)n+=(M[base[a]]>>s)&1;if(n>=1)d1|=1ull<<s;if(n>=2)d2|=1ull<<s;if(n>=3)d3|=1ull<<s;}vector<int>inds;U dm=(k==2?d2:d3);for(int z=0;z<M.size();z++)if((M[z]&dm)==dm)inds.push_back(z);
if(k==2){for(int a:inds){U req=d1&~M[a];for(int b:inds)if(b>=a&&(M[b]&req)==req){output(sel,{a,b});}}}
else {for(int a:inds){U reqG=d2&~M[a];vector<int>i2;for(int b:inds)if(b>=a&&(M[b]&reqG)==reqG)i2.push_back(b);for(int b:i2){U R=(d1&~(M[a]|M[b]))|(d2&~(M[a]&M[b]));if(!R){}for(int c:i2)if(c>=b&&(M[c]&R)==R)output(sel,{a,b,c});}}}
}cerr<<"changes "<<k<<" blocks "<<total<<" inequivalent-labelled-sets "<<seen.size()<<'\n';}

~~~~~~


<a id="item-6c6ba96ac441"></a>

### astra_max_plane/seven19_six_bundles.py

~~~~~~py
"""Independent enumerator of inclusion-minimal SIX-constraint covers: take a canonical subset of true double sources, then branch on entire unary bundles for a direction. Charge zero if omitting any of the six true contractions eliminates demand. Compile a parametrized copy without changing five-cut proof sources. Integer-only, no external solver."""
from pathlib import Path
import subprocess,sys
P=Path(__file__).resolve().parent
def compile0(folder):
 p=Path(folder);p.mkdir(exist_ok=True,parents=True);s=(P/'seven19_bundle_exact.cpp').read_text();u=(P/'seven19_bundle_csp.hpp').read_text()
 s=s.replace('array<int,5>','array<int,6>').replace('sing[5]','sing[6]').replace('e<5','e<6').replace('i<=5','i<=6').replace('array<Bundle,5>','array<Bundle,6>').replace('K=14-L','K=13-L').replace('<15-K','<12-K').replace('for(int m=1;','for(int m=0;').replace('max(0,3-d[e])','max(0,2-d[e])').replace('&&d[e]<=3','&&d[e]<=2')
 u=u.replace('array<Dom,5>','array<Dom,6>').replace('array<Table,5>','array<Table,6>').replace('R mins[5]','R mins[6]')
 # Optional exact leaf records chosen independently in the bundle domain search, for crosschecking full restricted-orbit catalogues rather than only their count.
 s=s.replace('vector<int>chosen;','vector<int>chosen; std::ofstream physicaldump;')
 s=s.replace('int G;ifstream f(d+', 'if(const char*t=getenv("EULER_BUNDLE_DUMP"))physicaldump.open(t);int G;ifstream f(d+')
 u=u.replace('if(at<0){hits++;return;}', 'if(at<0){hits++;if(physicaldump.is_open()){vector<int> v=chosen;for(int i=0;i<ng;i++){auto &a=ds[i];int w=0;while(!a.a[w])w++;int j=w*64+__builtin_ctzll(a.a[w]);for(int id:bb[order[i]].b[j].ids)if(id>=0)v.push_back(id);}sort(v.begin(),v.end());for(int id:v)physicaldump<<id<<" ";physicaldump<<"\\n";}return;}')
 (p/'six-bundle.cpp').write_text(s);(p/'seven19_bundle_csp.hpp').write_text(u)
 subprocess.run(['c++','-O2','-std=c++17','-march=native','-I'+str(P),p/'six-bundle.cpp','-o',p/'bundle'],check=True)
if __name__=='__main__':compile0(sys.argv[1])

~~~~~~


<a id="item-a24428f2ba08"></a>

### astra_max_plane/seven19_six_native_cutstates.py

~~~~~~py
"""Compress six real one-folds for an original six-cut response choice. All 63-point masks use short sides of a seven-label bipartition, as in the independently generated 223559 maximal six-dimensional traces. Known noncuts are kept as their ACTUAL restrictions. Further free rows can be enlarged, so full geometry and sharp integer weight-loss budgets remain valid."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import lru_cache
import sys,numpy as np
E=list(combinations(range(8),2));E7=list(combinations(range(7),2));v=[s for s in range(1,128)if s.bit_count()<=3];Q=(1<<63)-1;cuts=[sum(1<<i for i,s in enumerate(v)if(s>>a^s>>b)&1)for a,b in E7];Ly=[sum(1<<i for i,s in enumerate(v)if s.bit_count()==j)for j in range(1,4)];wt=lambda h:10*(h&Ly[0]).bit_count()+2*(h&Ly[1]).bit_count()+(h&Ly[2]).bit_count()
def data(g,known):
 G=[e for j,e in enumerate(E)if g>>j&1];Hs=[sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1)for a,b in G]+list(known)
 for j,(a,b)in enumerate(G):
  B=[1<<x for x in range(8)if x not in(a,b)]+[(1<<a)|(1<<b)];st=[min((t:=sum(B[i]for i in range(7)if s>>i&1)),255^t)for s in v];h=[sum(((x>>s)&1)<<i for i,s in enumerate(st))for x in Hs];assert h.count(0)==1;h.remove(0);cts=[i for i,c in enumerate(cuts)if c in h];assert len(cts)>=7 and all(h.count(cuts[i])==1 for i in cts);rem=51-sum(60-wt(x)for x in h);d=[max(0,7-sum(x>>i&1 for x in h))for i in range(63)];free=18-len(h);U=[];extras=[]
  for o in cts:
   sl=Q^cuts[o];n5=sum((x&sl).bit_count()==16 for x in h);U.append(max(0,7-n5))
  yield(j,rem,free,cts,d,U,h)
def collect(root,K,dest):
 root=Path(root);z=Path(dest);z.mkdir(exist_ok=True,parents=True);K=int(K);cost=Counter();ctr=Counter();count=0
 for d in sorted(root.glob(f'*-{K}')):
  if not(d/'x.keep').exists():continue
  lines=(d/'input').read_text().splitlines();g=int(d.name.split('-')[0]);nn=int(lines[0].split()[2]);H=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+nn]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');keys=np.fromfile(d/'x.key','<i4').reshape(-1,K)
  for i in ids:
   cases=list(data(g,[H[j]for j in keys[i]]));cost.update(c[1]for c in cases);ctr[min(c[1]for c in cases)]+=1;count+=1
   with(z/f'{g}-{i}').open('w')as f:
    print(len(cases),file=f)
    for j,rem,n,cts,need,U,h in cases:
     print(j,rem,n,len(cts),len(h),*cts,*need,*U,*h,file=f)
 print('actual source candidates',count,'all on-fold remaining harmonic budgets out of 60:',sorted(cost.items()),'minimum per core',sorted(ctr.items()))
if __name__=='__main__':collect(*sys.argv[1:])

~~~~~~


<a id="item-b891afff5914"></a>

### astra_max_plane/seven19_six_responder_replay.py

~~~~~~py
"""Six-cut envelope, choose an inclusion-minimal real noncut subcover jointly supplying two NEW cut edges in each of the SIX one-step quotients. Reuse the audited dynamic programs on actual three-cubes, not any five-cut-specific spectra or numeric 7D price bank. K=6 entails six physical double triggers; K=7 allows five doubles plus two singles etc."""
from pathlib import Path
import sys,subprocess,os
from seven19_response_rank_input import go as build
P=Path(__file__).resolve().parent
def run(folder,atlas,k,*targets):
 z=Path(folder).resolve();z.mkdir(exist_ok=True,parents=True);k=int(k);assert 6<=k<=12
 g=[int(q.split()[0])for q in Path(atlas).read_text().splitlines()if q.split()[1]=='6'];assert len(set(g))==len(g)
 if targets:
  target=list(map(int,targets));assert len(set(target))==len(target) and set(target)<=set(g);g=target
 s=(P/'seven19_response_rank_early.cpp').read_text();s=s.replace('array<int,5>','array<int,6>').replace('e==5','e==6').replace('i<5','i<6').replace('j<5','j<6').replace('e<5','e<6').replace('sing.resize(5)','sing.resize(6)').replace('K=14-L','K=13-L').replace('d<15-K','d<12-K').replace('int mu=1;mu<','int mu=0;mu<').replace('pc(m[e])-4','pc(m[e])-5').replace('max(0,3-n0)','max(0,2-n0)')
 cc=z/'six.cpp';exe=z/'six'
 if not cc.is_file() or cc.read_text()!=s or not exe.is_file():
  cc.write_text(s);subprocess.run(['c++','-O3','-std=c++17','-march=native',cc,'-o',exe],check=True)
 for G in g:
  d=z/f'{G}-{k}';left=13-k;cache=z/f'generic-q{left}';stock=os.environ.get('EULER_QSUB')
  if stock and not cache.exists() and (gq:=Path(stock)/f'q{left}').is_file():os.link(gq,cache)
  if not (d/'input').exists():build(d,G,left,cache)
  if stock:
   for n in range(left+1,8):
    if not(d/f'q{n}').exists():os.link(Path(stock)/f'q{n}',d/f'q{n}')
  p=subprocess.run([exe,d,'minimal'],stdout=subprocess.PIPE,text=True,check=True);print(p.stdout,end='',flush=True);(d/'count').write_text(p.stdout)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-0a0d0df47520"></a>

### astra_max_plane/seven19_six_star_replay.py

~~~~~~py
"""Fresh complete replay for the 6-leaf star plus isolated label. Crossbind both canonical 6-source sets to the two native original coordinate certificates, and verify that K>6 is eliminated by both geometrically correct integer recursions."""
from pathlib import Path
from seven19_six_responder_replay import run
from seven19_six_bundles import compile0
from seven19_seed_price_replay import replay
import os,sys,subprocess,json,struct
P=Path(__file__).resolve().parent;G=220336128
def main(dst):
 p=Path(dst).resolve();p.mkdir(exist_ok=True,parents=True);assert not(p/'generic-q7').exists();al=p/'case';al.write_text(f'{G} 6\n');compile0(p)
 for k in range(6,13):
  if k>6:os.environ['EULER_QSUB']=str(p/'bounds')
  run(p,al,k,str(G));d=p/f'{G}-{k}';left=13-k;q=p/'bounds';q.mkdir(exist_ok=True);os.link(d/'qsub',q/f'q{left}');a=(d/'count').read_text();b=subprocess.check_output([p/'bundle',d,'--csp'],text=True);print(b,flush=True)
  if k>6:assert a.rstrip().endswith('sections 0')and b.rstrip().endswith('actual three-cubes 0');continue
  assert a.rstrip().endswith('sections 2') and b.rstrip().endswith('actual three-cubes 2');ln=(d/'input').read_text().splitlines();N=int(ln[0].split()[2]);H=[int(l.split()[0])+(int(l.split()[1])<<64)for l in ln[2:2+N]];ks=list(struct.iter_unpack('<6i',(d/'x.key').read_bytes()));assert len(ks)==2
  for j,ii in enumerate(ks):
   cert=P/'certificate_examples'/f'seven19_6star_terminal_{j}.small.json';data=json.loads(cert.read_text());assert int(data['g'])==G and sorted(int(h)for h in data['H'])==sorted(H[i]for i in ii);replay(cert,p/f'terminal{j}')
 print('PASS complete native original 6-star')
if __name__=='__main__':main(sys.argv[1])

~~~~~~
