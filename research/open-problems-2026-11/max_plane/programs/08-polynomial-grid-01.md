# 格点多项式与重数：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-5a18b10e0b48"></a>

### astra_max_plane/four15_catalog_independent.cpp

~~~~~~cpp
// Disjoint exact branching: for a deficient point choose its first allowable hit in the multiset, and forbid all earlier hitters for remaining sheets. Distinct orderings are never counted twice. No solver.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;using A=array<int,10>;using Q=array<int,15>;int cuts[10],len=0;vector<int>H,on[15];int nn,aa,bb;set<vector<int>>R;
int pop(int a){return __builtin_popcount((unsigned)a);}
void count0(Q req,int n,vector<unsigned char>&avail,vector<int>&picked){
 int maxr=*max_element(req.begin(),req.end()),sum=accumulate(req.begin(),req.end(),0);if(maxr>n||sum>6*n)return;
 if(!n){if(!maxr){auto cp=picked;sort(cp.begin(),cp.end());assert(R.insert(cp).second);}return;}assert(maxr>0);int p=-1,sz=100000;int must=0,need=0;for(int i=0;i<15;i++){if(req[i]==n)must|=1<<i;if(req[i])need|=1<<i;}
 auto good=[&](int id){return avail[id]&&(H[id]&must)==must&&sum-pop(H[id]&need)<=6*(n-1);};
 for(int i=0;i<15;i++)if(req[i]==maxr){int r=0;for(int id:on[i])r+=good(id);if(r<sz)sz=r,p=i;}if(!sz)return;vector<int>ban;
 for(int id:on[p])if(good(id)){picked.push_back(id);Q r=req;for(int i=0;i<15;i++)if(r[i]&&((H[id]>>i)&1))r[i]--;count0(r,n-1,avail,picked);picked.pop_back();avail[id]=0;ban.push_back(id);}for(int id:ban)avail[id]=1;
}
int main(int ac,char**av){ifstream f(av[1]);int h;while(f>>h){assert(h>0&&!((1<<15)&h));if(pop(h)<8){int i=H.size();H.push_back(h);for(int s=0;s<15;s++)if((h>>s)&1)on[s].push_back(i);}}assert(H.size()==410);array<int,2>E[10];int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){E[k]={i,j};for(int s=1;s<16;s++)if((s>>i^s>>j)&1)cuts[k]|=1<<(s-1);k++;}vector<A>p;array<int,5>q{0,1,2,3,4};do{A z{};for(int j=0;j<10;j++){array<int,2>t{q[E[j][0]],q[E[j][1]]};sort(t.begin(),t.end());z[j]=find(E,E+10,t)-E;}p.push_back(z);}while(next_permutation(q.begin(),q.end()));vector<char>seen(59049);int totals[2]{},nG[2]{},nlabel[2]{};vector<unsigned char>avail(H.size(),1);vector<int>picked;
 for(int g=0;g<59049;g++){if(seen[g])continue;A a{};int v=g,c=0;for(auto&j:a){c+=j=v%3;v/=3;}if(c!=10&&c!=11)continue;set<int>orb;for(auto&z:p){int h=0;for(int i=9;i>=0;i--)h=3*h+a[z[i]];orb.insert(h);seen[h]=1;}assert(*orb.begin()==g);Q r{};for(int s=0;s<15;s++){int cnt=0;for(int j=0;j<10;j++)if(cuts[j]>>s&1)cnt+=a[j];r[s]=max(0,7-cnt);}R.clear();count0(r,15-c,avail,picked);if(!R.empty()){nG[c-10]++;nlabel[c-10]+=orb.size();totals[c-10]+=R.size()*orb.size();}}
 cerr<<"independent native 4D enumeration: "<<nG[0]<<'/'<<nlabel[0]<<'/'<<totals[0]<<", "<<nG[1]<<'/'<<nlabel[1]<<'/'<<totals[1]<<endl;assert(totals[0]==824&&totals[1]==180&&nG[0]==7&&nlabel[0]==321&&nG[1]==1&&nlabel[1]==10);}

~~~~~~


<a id="item-f1dc9c61f79e"></a>

### astra_max_plane/four15_complete_graphs.py

~~~~~~py
"""All genuine 4D sevenfold systems with 15 sheets, including 10- and 11-cut cases: phase graph catalogue plus independent exhaustive raw noncut completions, original point masks and ranks."""
from four15_real_templates import *
def main(save=None):
 pp=list(itertools.permutations(range(5)));mp=[[E.index(tuple(sorted([p[i],p[j]])))for i,j in E]for p in pp]
 pc={w for w in itertools.product(range(3),repeat=10)if sum(w)==10};base=len(pc);gen=[];count=0;sig=Counter()
 while pc:
  g=min(pc);orb={tuple(g[j]for j in m)for m in mp};pc-=orb;d=tuple(max(0,7-sum(z*((h>>s)&1)for h,z in zip(C,g)))for s in V);count+=1
  if YES(d,5):gen.append((g,len(orb),d))
 print('ten-cut graphs',base,'/',count,'nonempty',len(gen),sum(o for _,o,d in gen),flush=True);out=[];nn=0
 for g,o,d in gen:
  U=allactual(d,5);assert U;nn+=o*len(U);print('graph',g,'orbit',o,'completions',len(U),flush=True);out.append([g,o,U])
  for row in U:sig[tuple(sorted((rank[h],h.bit_count())for h in row))]+=o
 print('total ten-cut raw systems',nn,'ranks/sizes',sig,flush=True)
 if save:Path(save).write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':main(*sys.argv[1:])

~~~~~~


<a id="item-e4f4e58e5bf6"></a>

### astra_max_plane/four15_extremal_graphs.py

~~~~~~py
"""Exact cut graphs of four-dimensional, 15-sheet 7-covers with maximal actual cut count 11; noncuts may originally have arbitrary nonmaximal traces. Adapt the verified 15-row graph DFS to the relevant smaller resource pair. No optimizer."""
from pathlib import Path
import sys,subprocess
from four_truecuts import D
P=Path(__file__).resolve().parent
def run(out,marked=0):
 d=Path(out);d.mkdir(parents=True,exist_ok=True);s=(P/'four16_highcut_catalog.cpp').read_text().replace('if(c<11||c>14)continue;','if(c!=11||*max_element(w.begin(),w.end())>2)continue;').replace('int n=16-c;','int n=15-c;').replace('for(int i=11;i<=14;i++)','for(int i=11;i<=11;i++)');f=d/'src.cpp';f.write_text(s);q=sorted({h>>1 for h in D if h.bit_count()<8},key=lambda v:(-v.bit_count(),v));mp=sum(1<<((1<<i)-1 if i<4 else 14)for i in range(5)if marked>>i&1);F=[]
 for v in q:
  if not any(v&w==v and (v^w)&mp==0 for w in F):F.append(v)
 (d/'trace').write_text(''.join(str(v)+'\n'for v in F));subprocess.run(['c++','-O1','-std=c++17',f,'-o',d/'run'],check=True);subprocess.run([d/'run',d/'trace',d/'catalog',str(marked)],check=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)

~~~~~~


<a id="item-fe168ee094cb"></a>

### astra_max_plane/four15_real_lifts.py

~~~~~~py
from four15_real_templates import run,P,C,E,V
from pathlib import Path
from collections import Counter
import json
U=run();L=json.loads((P/'certificate_examples/four15_extreme_real_five_lifts.json').read_text());assert {(i,m)for i,m,x in L}=={(i,m)for i in range(18)for m in range(5)}and len(L)==90
for i,m,B in L:
 # 5D folded coordinates 0,1,2,3 = unmarked source labels, 4,5 = newly split ones; summing last pair gives 4D trace on the ORIGINAL five labels.
 cs=[]
 for d,a in B:
  assert len(a)==6 and sum(a)==2*d;z=iter(a[:4]);y=[a[4]+a[5]if j==m else next(z)for j in range(5)];cs.append(sum(1<<s for s in range(1,16)if sum(y[j]for j in range(5)if s>>j&1)==d))
 assert Counter(cs)==Counter([*C,C[0],*U[i]]);FULL=[(1,[0,0,0,0,1,1])]*2+B;assert all(sum(sum(a[j]for j in range(6)if s>>j&1)==d for d,a in FULL)>=7 for s in range(1,32))
print('PASS 90 genuine five-dimensional sevenfold lifts, each from its specified complete four-dimensional primitive template and split label')

~~~~~~


<a id="item-efa0dc723e54"></a>

### astra_max_plane/four15_real_templates.py

~~~~~~py
"""Independent stdlib core: all actual four-dimensional, 15-sheet sevenfold systems with 11 true cuts, including every possible proper noncut subtrace. A genuine trace list is recovered by the exact finite-affine-hull test (all_realisable_four). Optional JSON includes every split and fully verified 5D positive lifts; no solver NO used."""
import sys,itertools,json
from pathlib import Path
from functools import cache
from collections import Counter
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'astra_cube6/small'));from all_realisable_four import C as catalogue,xs
E=list(itertools.combinations(range(5),2));V=list(range(1,16));C=[sum(1<<s for s in V if (s>>i^s>>j)&1)for i,j in E];F=[sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1)for h in catalogue];rank={sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1):r for h,r in catalogue.items()};fl=[h for h in F if h.bit_count()<8 and h];fm=[h for h in fl if not any(h!=q and h&q==h for q in fl)];assert len(F)==421 and len(fm)==115
ix=[[(h,j)for j,h in enumerate(fm)if h>>v&1]for v in V];empty=0
@cache
def YES(need,n):
 if max(need)>n or sum(need)>6*n:return False
 if not any(need):return True
 i=max(range(15),key=lambda j:need[j]);return any(YES(tuple(max(0,q-(h>>s&1))for s,q in zip(V,need)),n-1)for h,j in ix[i])
@cache
def allactual(need,n):
 if max(need)>n or sum(need)>6*n:return ()
 if n==0:return ((),)if not any(need)else ()
 i=max(range(15),key=lambda j:need[j]);assert need[i]>0;U=set()
 for h in fl:
  if not(h>>(i+1)&1):continue
  r=tuple(max(0,q-(h>>s&1))for s,q in zip(V,need));
  for z in allactual(r,n-1):U.add(tuple(sorted((h,*z))))
 return tuple(sorted(U))

def run():
 perm=list(itertools.permutations(range(5)));mp=[[E.index(tuple(sorted([p[i],p[j]])))for i,j in E]for p in perm];pc={w for w in itertools.product(range(3),repeat=10)if sum(w)==11};assert len(pc)==8350;no=0;yes=0;obs=[]
 while pc:
  g=min(pc);orb={tuple(g[j]for j in m)for m in mp};pc-=orb;d=tuple(max(0,7-sum(z*((h>>s)&1)for h,z in zip(C,g)))for s in V)
  if YES(d,4):yes+=1;obs.append((g,len(orb),d))
  else:no+=1
 assert (no,yes)==(99,1);g,o,need=obs[0];assert sorted(g)==[1]*9+[2]and o==10
 # Fix duplicate as first edge rather than canonical representative chosen by the enumeration.
 need=tuple(max(0,7-sum(h>>s&1 for h in C+[C[0]]))for s in V);U=allactual(need,4);S=(1,2,4,8,15);A={h for h in fl if sum(h>>s&1 for s in S)==3 and h.bit_count()==6};pp={h for h in fl if all([h.bit_count()==4,sum(h>>s&1 for s in S)==4])};assert len(U)==18 and all(sum(h in pp for h in z)==1 and sum(h in A for h in z)==3 and all(rank[h]==4 for h in z)for z in U)
 for z in U:assert all(sum(h>>s&1 for h in [*C,C[0],*z])>=7 for s in V)
 pm=[p for p in perm if set(p[:2])=={0,1}];roots=set(U);orbits=[]
 for z in U:
  if z not in roots:continue
  OO=set()
  for p in pm:
   def trans(h):
    ans=0
    for v in V:
     if h>>v&1:
      y=sum(1<<p[i] for i in range(5)if v>>i&1);y=min(y,y^31);ans|=1<<y
    return ans
   OO.add(tuple(sorted(map(trans,z))))
  assert OO<=set(U);roots-=OO;orbits.append(len(OO))
 assert not roots;print('PASS 8350 labelled cut graphs -> 100 isomorphism types -> one K5 + doubled edge. 18 real completions per doubled edge, 180 labelled in all; orbit sizes at fixed double edge=',orbits);return U
if __name__=='__main__':run()

~~~~~~


<a id="item-6a3ea9871b8a"></a>

### astra_max_plane/four16_all_models.cpp

~~~~~~cpp
// Disjoint exact branching: for a deficient point choose its first allowable hit in the multiset, and forbid all earlier hitters for remaining sheets. Distinct orderings are never counted twice. No solver.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;using A=array<int,10>;using Q=array<int,15>;int cuts[10],len=0;vector<int>H,on[15];int nn,aa,bb;set<vector<int>>R;
int pop(int a){return __builtin_popcount((unsigned)a);}
void count0(Q req,int n,vector<unsigned char>&avail,vector<int>&picked){
 int maxr=*max_element(req.begin(),req.end()),sum=accumulate(req.begin(),req.end(),0);if(maxr>n||sum>6*n)return;
 if(!n){if(!maxr){auto cp=picked;sort(cp.begin(),cp.end());assert(R.insert(cp).second);}return;}assert(maxr>0);int p=-1,sz=100000;int must=0,need=0;for(int i=0;i<15;i++){if(req[i]==n)must|=1<<i;if(req[i])need|=1<<i;}
 auto good=[&](int id){return avail[id]&&(H[id]&must)==must&&sum-pop(H[id]&need)<=6*(n-1);};
 for(int i=0;i<15;i++)if(req[i]==maxr){int r=0;for(int id:on[i])r+=good(id);if(r<sz)sz=r,p=i;}if(!sz)return;vector<int>ban;
 for(int id:on[p])if(good(id)){picked.push_back(id);Q r=req;for(int i=0;i<15;i++)if(r[i]&&((H[id]>>i)&1))r[i]--;count0(r,n-1,avail,picked);picked.pop_back();avail[id]=0;ban.push_back(id);}for(int id:ban)avail[id]=1;
}
int main(int ac,char**av){assert(ac==5);int wanted=atoi(av[4]);assert(wanted>=12&&wanted<=14);ifstream f(av[1]),gc(av[2]);ofstream out(av[3]);int h;while(f>>h){assert(h>0&&!((1<<15)&h));if(pop(h)<8){int i=H.size();H.push_back(h);for(int s=0;s<15;s++)if((h>>s)&1)on[s].push_back(i);}}assert(H.size()==410);int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){for(int s=1;s<16;s++)if((s>>i^s>>j)&1)cuts[k]|=1<<(s-1);k++;}vector<unsigned char>avail(H.size(),1);vector<int>picked;long long total=0,classified=0;string ln;while(getline(gc,ln)){istringstream q(ln);int c,g,orb,ok;q>>c>>g>>orb>>ok;if(c!=wanted||!ok)continue;Q r{};for(int s=0;s<15;s++){int cnt=0;for(int j=0;j<10;j++)if(cuts[j]>>s&1)cnt+=(g>>(2*j))&3;r[s]=max(0,7-cnt);}R.clear();count0(r,16-c,avail,picked);assert(!R.empty());out<<g<<' '<<orb<<' '<<R.size()<<endl;for(auto&row:R){for(auto id:row)out<<(H[id]<<1)<<' ';out<<'\n';}total+=orb*R.size();classified++;}cerr<<"16/7 full raw projected templates c="<<wanted<<" graph orbits "<<classified<<" labelled systems "<<total<<endl;}
~~~~~~


<a id="item-296782d73ae4"></a>

### astra_max_plane/four16_highcut_catalog.cpp

~~~~~~cpp
// Exact 4D 16-plane sevenfold covers with c>=11 true cuts. Cut edges on five labels can repeat at most 3 (folding leaves >=13 planes in dimension 3). Every proper noncut trace is contained in a maximal noncut trace. All tests integer; every YES includes genuine native masks.
#include <algorithm>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <fstream>
#include <unordered_map>
using namespace std;using u64=uint64_t;using A=array<int,10>;
int marked_points=0,marked_labels=0,pad=0;vector<int>face,cut;array<array<int,2>,10>ed;array<vector<int>,15>on;vector<array<int,10>>acts;long long nodes=0;map<int,unordered_map<u64,short>>memo;
int pop(int x){return __builtin_popcount((unsigned)x);}
int permute_graph(int g,A const&p){int z=0;for(int i=0;i<10;i++)z|=((g>>(2*i))&3)<<(2*p[i]);return z;}
u64 knock(u64 r,int m){for(int j=0;j<15;j++)if((m>>j&1)&&((r>>(3*j))&7))r-=u64(1)<<(3*j);return r;}
int solve(int n,u64 r){if(!r)return -2;if(n==0)return -1;auto&me=memo[n];auto it=me.find(r);if(it!=me.end())return it->second;++nodes;int f=-1,mx=0,sum=0,must=0,need=0;for(int j=0;j<15;j++){int v=(r>>(3*j))&7;sum+=v;if(v>n)return me[r]=-1;if(v)need|=1<<j;if(v==n)must|=1<<j;if(v>mx||(v==mx&&v&&on[j].size()<on[f].size()))f=j,mx=v;}assert(f>=0);if(sum>6*n)return me[r]=-1;vector<pair<int,int>>op;for(int i:on[f])if((face[i]&must)==must && !(face[i]&marked_points&~need)){int v=pop(face[i]&need);if(sum-v<=6*(n-1))op.push_back({-v,i});}sort(op.begin(),op.end());for(auto [v,i]:op){u64 rr=knock(r,face[i]);if(solve(n-1,rr)!=-1)return me[r]=i;}return me[r]=-1;}
int main(int ac,char**av){if(ac>3){marked_labels=atoi(av[3]);for(int i=0;i<5;i++)if(marked_labels>>i&1){int s=i<4?(1<<i):15;marked_points|=1<<(s-1);}}ifstream f(av[1]);int z;while(f>>z)face.push_back(z);assert(!face.empty());while(pad<(int)face.size()&&(face[pad]&marked_points))pad++;assert(pad<face.size());for(int i=0;i<face.size();i++)for(int j=0;j<15;j++)if(face[i]>>j&1)on[j].push_back(i);int id=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){ed[id++]={i,j};int h=0;for(int x=1;x<16;x++)if((x>>i^x>>j)&1)h|=1<<(x-1);cut.push_back(h);}array<int,5>p{0,1,2,3,4};do{int pp=0;for(int i=0;i<5;i++)if(marked_labels>>i&1)pp|=1<<p[i];if(pp!=marked_labels)continue;A a;for(int j=0;j<10;j++){int u=p[ed[j][0]],v=p[ed[j][1]];if(u>v)swap(u,v);a[j]=find(ed.begin(),ed.end(),array<int,2>{u,v})-ed.begin();assert(a[j]<10);}acts.push_back(a);}while(next_permutation(p.begin(),p.end()));vector<unsigned char>seen(1<<20);array<array<int,4>,15>res{};ofstream out(av[2]);
 for(int g=0;g<(1<<20);g++){if(seen[g])continue;int c=0;A w;for(int i=0;i<10;i++)c+=w[i]=(g>>(2*i))&3;if(c<11||c>14)continue;set<int>orb;for(auto&a:acts)orb.insert(permute_graph(g,a));assert(*orb.begin()==g);for(int o:orb)seen[o]=1;int n=16-c;u64 r=0;array<int,15>cc{};for(int j=0;j<15;j++){int k=0;for(int i=0;i<10;i++)k+=w[i]*((cut[i]>>j)&1);cc[j]=k;r|=u64(max(0,7-k))<<(3*j);}bool over=false;for(int j=0;j<15;j++)if((marked_points>>j&1)&&cc[j]>7)over=true;int ans=over?-1:solve(n,r);bool yes=ans!=-1;res[c][0]++;res[c][1]+=orb.size();res[c][2]+=yes;res[c][3]+=yes*orb.size();out<<c<<' '<<g<<' '<<orb.size()<<' '<<yes;
 if(yes){for(int i=n;i;i--){int k=solve(i,r);if(k==-2)k=pad;assert(k>=0);out<<' '<<face[k];r=knock(r,face[k]);for(int j=0;j<15;j++)cc[j]+=(face[k]>>j)&1;}assert(!r&&*min_element(cc.begin(),cc.end())>=7);for(int j=0;j<15;j++)if(marked_points>>j&1)assert(cc[j]==7);}out<<'\n';}
 for(int i=11;i<=14;i++){cerr<<i;for(int v:res[i])cerr<<' '<<v;cerr<<'\n';}cerr<<"memo residuals "<<nodes<<endl;}

~~~~~~


<a id="item-49f05edee2b4"></a>

### astra_max_plane/four16_highcut_catalog.py

~~~~~~py
from pathlib import Path
from four_truecuts import D
import sys,subprocess
P=Path(__file__).resolve().parent
def run(dd,marked=0):
 d=Path(dd);d.mkdir(exist_ok=True,parents=True);x=[q>>1 for q in D if q.bit_count()<8];xx=sorted(set(x),key=lambda v:(-v.bit_count(),v));F=[]
 mp=sum(1<<((1<<i)-1 if i<4 else 14)for i in range(5)if marked>>i&1)
 for q in xx:
  if all((q&v!=q)or((q^v)&mp!=0)for v in F):F.append(q)
 print('real traces',len(D),'noncut maxima',len(F),flush=True);(d/'trace').write_text(''.join(str(q)+'\n'for q in F));e=d/'fourhi';subprocess.run(['c++','-std=c++17','-O2',P/'four16_highcut_catalog.cpp','-o',e],check=True);subprocess.run([e,d/'trace',d/'catalog',str(marked)],check=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)

~~~~~~


<a id="item-caa9034dc706"></a>

### astra_max_plane/four_79_diff_pencil.py

~~~~~~py
"""Exact GF(173) screen on the S5-equivariant contractions of four full real 20/39 generators,
with two derivatives overall. It only tests this finite family, not the full 79/154 real problem."""
import numpy as np,sys,itertools as I
from math import comb,prod
import sympy as sp
from hermite_mixed_exact import build,weights
from five_centered_kernel import tail_kernel
p=173
def gram_el(v,j):
 if j==0:return np.ones(len(v),dtype='int64')
 a=np.zeros(len(v),dtype='int64')
 for T in I.combinations(range(v.shape[1]),j):a+=np.prod(v[:,T],axis=1,dtype='int64')
 return a%p
def eva(P,terms,vs):
 V=np.stack(vs,axis=1)
 o=np.zeros((len(V),2),dtype='int64')
 tables=[]
 for i in range(4):
  q=[np.ones(len(V),dtype='int64')]
  for j in range(max(t[i] for t in terms)):q.append(q[-1]*V[:,i]%p)
  tables.append(q)
 for t,c in zip(terms,P):
  if not np.any(c):continue
  v=tables[0][t[0]].copy()
  for i in range(1,4):v=v*tables[i][t[i]]%p
  o+=v[:,None]*c[None,:]
 return o%p
def zz(val):v=sp.Rational(val);return int(v.p)*pow(int(v.q),-1,p)%p
def main():
 M,sh,Wi,N=build(16,15,29);B=np.array(M.tolist(),dtype=object)%p;B=B.astype('int32');bsh=list(weights([3,2,1,2],14));bw=np.array([sum(d*v for d,v in zip([3,2,1,2],s)) for s in bsh]);K,_,_=tail_kernel(B[bw<14],p);assert K.shape[1]==2
 Ka=np.array(sh)@np.arange(1,5)==16
 BA=B[bw==14].astype('int64')@K%p;SA=np.array(sh)[Ka];SB=np.array(bsh)[bw==14];Acoeff=K[Ka];n=np.array(list(map(zz,N)))
 def J(v,neg):
  h=np.ones(5,dtype='int64');h[-neg:]=-1;s=h.sum();ds=v.sum(axis=1);iv=pow(int(s),-1,p)
  dr=(3*iv*(v-h[None,:]*ds[:,None]*iv))%p;plus=dr[:,:5-neg];minus=dr[:,5-neg:]
  if neg==1:
   x=[2*((-1)**j)*n[j-1]*gram_el(plus,j)%p for j in range(1,5)];g=eva(Acoeff,SA,x)
  else:
   x=[-36*gram_el(plus,3)%p,36*gram_el(plus,2)%p,-36*gram_el(plus,1)%p,-216*gram_el(minus,2)%p];g=eva(BA,SB,x)
  hh=np.ones(len(v),dtype='int64')
  for i,j in I.combinations(range(5),2):
   den=h[i]+h[j]
   hh=hh*((v[:,i]+v[:,j]) if den==0 else den)%p
  return g*hh[:,None]%p
 # exact univariate interpolation differentiation for degree20 at zero
 deg=20;V=np.array([[pow(i,j,p)for j in range(deg+1)] for i in range(deg+1)],dtype='int32')
 Kk,_,_=tail_kernel(np.hstack([V,np.eye(deg+1,dtype='int32')]),p)
 Vinv=(-Kk[:deg+1])%p
 assert np.all((V@Vinv-np.eye(deg+1,dtype='int32'))%p==0)
 def features(v,neg):
  Z=J(v,neg);G=[];D=[];dirs=np.vstack((np.eye(5,dtype='int32'),np.ones(5,dtype='int32')))
  for ed in dirs:
   A=np.stack([J((v+i*ed[None,:])%p,neg) for i in range(deg+1)],axis=0)
   G.append(np.sum(Vinv[1,:,None,None]*A,axis=0)%p)
   D.append((2*np.sum(Vinv[2,:,None,None]*A,axis=0))%p)
  G=np.stack(G,axis=1);D=np.stack(D,axis=1);features=[]
  def fac(a):return np.prod(Z[:,a],axis=1,dtype='int64')%p
  for ai in range(2):
   for other in I.combinations_with_replacement(range(2),3):
    f=fac(other);features.extend([D[:,:5,ai].sum(axis=1)*f%p,D[:,5,ai]*f%p])
  for ai,aj in I.combinations_with_replacement(range(2),2):
   for other in I.combinations_with_replacement(range(2),2):
    f=fac(other);features.extend([(G[:,:5,ai]*G[:,:5,aj]).sum(axis=1)*f%p,G[:,5,ai]*G[:,5,aj]*f%p])
  return np.stack(features,axis=1)
 ran=np.random.default_rng(481946);X=np.vstack([features(ran.integers(p,size=(65,5),dtype='int64'),a) for a in [1,2]]).astype('int32')
 Z,_,_=tail_kernel(X,p);print('two red leading jets: matrix',X.shape,'rank',X.shape[1]-Z.shape[1],'kernel',Z.shape[1],flush=True)
 if not Z.shape[1]:return
 # evaluate the actual homogeneous pencil off the red points and its second contractions at the true white;
 # all normalized points chosen away from S1=0 by evaluating the homogeneous expression instead.
 def full(u):
  e=[gram_el(u,j) for j in range(6)];S=e[1]
  Q=[e[j]*(-3)**j%p for j in range(6)];X=[]
  for j in range(1,5):
   l=4-j;d=j+1
   X.append(sum(comb(5-v,l)*Q[v]*np.array([pow(int(t),d-v,p) for t in S])%p for v in range(d+1))%p*n[j-1]%p)
  R=np.zeros((len(u),2),dtype='int64')
  for a,c in zip(sh,K):
   deg=sum(i*v for i,v in zip([2,3,4,5],a));v=np.array([pow(int(x),29-deg,p) for x in S],dtype='int64')
   for i,t in enumerate(a):v=v*np.array([pow(int(x),int(t),p)for x in X[i]],dtype='int64')%p
   R+=v[:,None]*c[None,:]
  H=np.ones(len(u),dtype='int64')
  for i,g in I.combinations(range(5),2):H=H*(u[:,i]+u[:,g])%p
  return R%p*H[:,None]%p
 J0=J; J=lambda u,q:full(u);deg=39
 V=np.array([[pow(i,j,p)for j in range(deg+1)] for i in range(deg+1)],dtype='int32');H,_,_=tail_kernel(np.hstack([V,np.eye(deg+1,dtype='int32')]),p);Vinv=(-H[:deg+1])%p
 R=features(np.ones((1,5),dtype='int64'),0)
 print('retained nonzero white contractions?',bool(np.any(R.astype('int64')@Z%p)),'white rank test mod173',flush=True)
if __name__=='__main__':main()

~~~~~~


<a id="item-886c441d5ffb"></a>

### astra_max_plane/four_79_fixed_factor.py

~~~~~~py
"""Native restriction to the ordinary hyperplane u1+u2=0 with all five
homogeneous roots free; certify the exact H^q cap on the finite kernel. Use
derivatives via degree154 Lagrange interpolation at 155 distinct elements."""
import numpy as np,sys,itertools as it,math,random
from pathlib import Path
from verify_79_split_witness import shapes
from descend_79_kernel import null
p=173;D=154;N=77;K=79
S=shapes(K,D);weights=S@np.array([2,3,4,5]);pw=np.array([[pow(x,j,p) for j in range(155)] for x in range(p)],dtype='int32')
bs=np.array([math.comb(2*j,j)%p for j in range(N+1)],dtype='int32')
inv=[0]+[pow(j,-1,p) for j in range(1,p)]
sub=[m for m in range(32) if m.bit_count()%2==0]
def native(u):
 B=sum(x*x for x in u)*inv[5]%p;assert B
 t=[(1-x*x*inv[B])*inv[4]%p for x in u];e=[1]+[0]*5
 for x in t:
  for j in range(5,0,-1):e[j]=(e[j]+x*e[j-1])%p
 assert not e[1];v=np.ones(len(S),dtype='int32')
 for j in range(4):v=v*pw[e[j+2],S[:,j]]%p
 h={0:np.array([1]+[0]*N,dtype='int32')};bases=[bs*pw[x,:N+1]%p for x in t];wgt=np.zeros(N+1,dtype='int32')
 for m in range(1,32):
  b=m&-m;h[m]=np.convolve(h[m^b],bases[b.bit_length()-1])[:N+1]%p
 for m in sub:
  cap=(D-m.bit_count())//2;fac=pow(B,cap,p)*math.prod(u[j] for j in range(5) if m>>j&1)%p
  wgt[:cap+1]=(wgt[:cap+1]+fac*np.cumsum(h[m][:cap+1],dtype='int32')[::-1])%p
 return (v*wgt[weights]%p).astype('uint8')
def lower_coefs(grid,R):
 # full evaluation vector to truncated power coefficients via sampled Lagrange
 whole=[1]+[0]*R
 for x in grid:
  for j in range(R,0,-1):whole[j]=(whole[j-1]-x*whole[j])%p
  whole[0]=-x*whole[0]%p
 A=[]
 for x in grid:
  if not x:
   q=[1]+[0]*(R-1)
   for y in grid:
    if not y:continue
    for j in range(R-1,0,-1):q[j]=(q[j-1]-y*q[j])%p
    q[0]=-y*q[0]%p
  else:
   q=[];last=0
   for i in range(R):last=(last-whole[i])*inv[x]%p;q.append(last)
  den=math.prod(int((x-y)%p) for y in grid if y!=x)%p;A.append([v*inv[den]%p for v in q])
 X=np.array(A,dtype='int64').T;H=pw[grid,:D+1].astype('int64');assert np.array_equal(X@H%p,np.eye(R,D+1,dtype='int64'));return X
def run(file,num=55):
 q=np.load(file);M=(q['K'] if str(file).endswith('.npz') else q).astype('float64');rng=random.Random(1395244);Cs=[]
 for i in range(num):
  a,b,c,d=[rng.randrange(1,p)for _ in range(4)];grid=[x for x in range(p) if (a*a+(x-a)**2+b*b+c*c+d*d)%p][:D+1];L=lower_coefs(grid,9)
  V=np.stack([native((a,(x-a)%p,b,c,d)) for x in grid]);U=(V.astype('float64')@M).astype('int64')%p;C=L@U%p;assert not np.any(C[:4]),(i,'mandatory H^4 failed')
  Cs.append(C)
  if i%10==9 or i+1==num:
   G=np.stack(Cs);dims=[null(G[:,:t].reshape(-1,M.shape[1])).shape[1] for t in range(4,9)]
   print(i+1,'generic restrictions; dimensions for H^4..H^8',dims,flush=True)
   if dims[1]==0:
    A=G[:,4].astype('int64').copy();ids=np.arange(len(A));det=1
    for j in range(42):
     u=j+int(np.flatnonzero(A[j:,j])[0]);A[[j,u]]=A[[u,j]];ids[[j,u]]=ids[[u,j]]
     x=int(A[j,j]);det=det*x%p;A[j]=A[j]*inv[x]%p
     A[j+1:]=(A[j+1:]-A[j+1:,j,None]*A[j])%p
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix
    assert int(DomainMatrix.from_list(G[ids[:42],4].tolist(),GF(p)).det())%p==det
    print('42 labelled order-four sites (0-based) and determinant mod173',ids[:42].tolist(),det,flush=True)
    break
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 55)

~~~~~~


<a id="item-3a4ed149e5d9"></a>

### astra_max_plane/four_79_trace_coordinates.py

~~~~~~py
"""Second native hyperplane restriction via genuine Taylor arithmetic to order four.
Recover the 42-dimensional mod-173 trace code in the small symmetric ternary J of degree 45.
The interpolation and holdouts here are diagnostics for all stored sampled vectors.
The companion full-coefficient witness verifier already proves one true solution."""
import numpy as np,sys,math,random,functools,itertools
from four_79_fixed_factor import p,N,D,S,weights,bs,sub,inv,native,lower_coefs
from five_centered_kernel import tail_kernel
R=5;one=np.array([1,0,0,0,0],dtype='int64');zero=one*0
def mul(A,B):
 # broadcast leading axes; last dimension is truncated Taylor series
 a=np.broadcast_shapes(A.shape[:-1],B.shape[:-1]);C=np.empty(a+(R,),dtype='int64')
 for i in range(R):C[...,i]=sum(A[...,j]*B[...,i-j] for j in range(i+1))%p
 return C
def power(A,n):
 Q=one
 while n:
  if n&1:Q=mul(Q,A)
  n//=2
  if n:A=mul(A,A)
 return Q
def inverse(A):
 B=zero.copy();B[0]=inv[int(A[0])]
 for t in range(1,R):B[t]=-sum(A[j]*B[t-j] for j in range(1,t+1))*B[0]%p
 return B
def pp(A,n):
 Q=[one]
 for k in range(n):Q.append(mul(Q[-1],A))
 return np.stack(Q)
def tay(a,b,c,d):
 u=np.array([a,-a,b,c,d])[:,None]*one[None,:]%p;u[1,1]=1
 squares=mul(u,u);B=squares.sum(axis=0)*inv[5]%p
 t=(one[None,:]-mul(squares,inverse(B)))*inv[4]%p
 e=[one.copy()]+[zero.copy() for _ in range(5)]
 for s in t:
  for j in range(5,0,-1):e[j]=(e[j]+mul(s,e[j-1]))%p
 assert not any(e[1])
 f=np.broadcast_to(one,(len(S),R))
 for j in range(4):
  T=pp(e[j+2],int(S[:,j].max()));f=mul(f,T[S[:,j]])
 tab=[bs[:,None]*pp(v,N)%p for v in t]
 base=np.zeros((N+1,R),dtype='int64');base[0,0]=1;H={0:base};U={0:one};BP=pp(B,N);W=np.zeros((N+1,R),dtype='int64')
 for m in range(32):
  if m:
   j=(m&-m).bit_length()-1;pr=m^(1<<j);U[m]=mul(U[pr],u[j]);h=np.empty_like(base)
   for w in range(R):h[:,w]=sum(np.convolve(H[pr][:,r],tab[j][:,w-r])[:N+1] for r in range(w+1))%p
   H[m]=h
  if m in sub:
   l=(D-m.bit_count())//2;W[:l+1]=(W[:l+1]+mul(mul(U[m],BP[l]),np.cumsum(H[m][:l+1],axis=0,dtype='int64')[::-1]%p))%p
 return np.sum(f*W[weights,::-1],axis=1)%p
def run(K,n=265):
 rng=random.Random(1395244);jsh=[(45-2*b-3*c,b,c) for c in range(16) for b in range((45-3*c)//2+1)];U=[];Z=[];filt=0
 while len(U)<n:
  a,b,c,d=[rng.randrange(1,p) for _ in range(4)];v=[a,-a,b,c,d];u=[(x*x-a*a)%p for x in v[2:]];sig=[sum(u)%p,(u[0]*u[1]+u[0]*u[2]+u[1]*u[2])%p,math.prod(u)%p]
  fac=math.prod((v[i]+v[j])**4 for i,j in itertools.combinations(range(5),2) if (i,j)!=(0,1))*math.prod((x-y)**4 for x,y in itertools.combinations(v[2:],2))*math.prod((x-y)**2 for x,y in itertools.combinations(u,2))%p
  if not (fac and sum(x*x for x in v)%p):continue
  r=tay(a,b,c,d);y=r.astype('float64')@K.astype('float64');filt+=1
  if len(U)<2:
   g=[i for i in range(p) if (sum(x*x for x in v)+(i-a)**2-a*a)%p][:D+1];L=lower_coefs(g,5)[4];old=np.stack([native((a,(i-a)%p,b,c,d)) for i in g]);assert np.array_equal(L@old%p,r)
  jv=y.astype('int64')*inv[fac]%p;Z.append(jv);U.append([math.prod(pow(x,i,p) for x,i in zip(sig,t))%p for t in jsh])
  if len(U)%40==0:print('native jets',len(U),flush=True)
 A=np.array(U,dtype='int32');Y=np.array(Z,dtype='int32');ker,_,free=tail_kernel(np.hstack((A,Y)),p)
 print('J monomials,shape,rank/extra',len(jsh),A.shape,'all observed trace-kernel projdim',ker.shape[1],flush=True)
 assert ker.shape[1]==42 and free==list(range(len(jsh),len(jsh)+42))
 C=(-ker[:len(jsh)])%p;assert np.all(A.astype('int64')@C%p==Y)
 import sympy as sp
 x,y=sp.symbols('x y');G=sp.Poly(0,x,y,modulus=p)
 for j in range(4):
  f=sp.Poly.from_dict({(b,c):int(v) for (_,b,c),v in zip(jsh,C[:,j]) if v},(x,y),modulus=p)
  G=sp.gcd(G,f)
 print('common gcd of first four trace columns on e1=1, degree=',G.total_degree(),'dict',G.as_dict(),flush=True)
 V=np.any(C!=0,axis=1);print('least e1/e2/e3 degrees',np.array(jsh)[V].min(axis=0),'nonzero support count',sum(V))
 np.savez_compressed('astra_max_plane/certificate_examples/four_79_ternary_trace_mod173.npz',J=C,exps=np.array(jsh,dtype='int32'))
if __name__=='__main__':run(np.load(sys.argv[1])['K'],int(sys.argv[2]) if len(sys.argv)>2 else 265)

~~~~~~


<a id="item-571aee312559"></a>

### astra_max_plane/four_all_cut_spectrum.py

~~~~~~py
"""Complete actual-cut spectrum of real four-cube covers. Pure integer verification from 55 explicit real equations; finite cone bases; optional explicit integer-real witness at arbitrary parameters. No optimizer and no library beyond the Python standard library."""
from pathlib import Path
from collections import Counter
import json,sys
P=Path(__file__).resolve().parent;X=tuple(range(1,16));BETA=(0,5,4,3,2,3)
def bounds(k,m):
 if k==0:return (0,m)
 if k==1:return (0,m)if m>=4 else (1,0)
 t=12*m-25*k
 if t<0:return (1,0)
 l=max(0,(15*k+BETA[k%6]-6*m)//2)+(2 if t==2 else 1 if t==1 else 0);u=min(m,2*m-(5*k+1)//2)
 if t==1:u-=1+(k==11)
 elif(k,m)in [(7,15),(9,19),(21,44)]:u-=1
 return l,u
def ok(k,m,c):
 if min(k,m,c)<0:return False
 l,u=bounds(k,m);t=12*m-25*k;p=c-3*m+5*k
 return l<=c<=u and not(t==0 and k>=2 and p in (1,2,4,7)or t==1 and k>=2 and p in (3,4))
def prep():
 data=json.loads((P/'certificate_examples/four_all_cut_spectrum.json').read_text());eq={int(key):z for key,z in data['equations'].items()};base={tuple(map(int,key.split(','))):tuple(map(tuple,z))for key,z in data['seeds'].items()}
 for h,(d,*a)in eq.items():assert d>0 and len(a)==4 and h==sum(1<<x for x in X if sum(a[j]for j in range(4)if x>>j&1)==d)
 for (k,m,c),z in base.items():assert all(h in eq and n>0 for h,n in z)and sum(n for h,n in z)==m and sum(n for h,n in z if h.bit_count()==8)==c and min(sum(n for h,n in z if h>>x&1)for x in X)>=k and ok(k,m,c)
 reach={(0,0):1};upper=(5*37+1)//2+2
 for k in range(38):
  for m in range(1,upper+1):
   v=0
   for kr,mr,cr in base:v|=reach.get((k-kr,m-mr),0)<<cr
   reach[k,m]=v
 n=0
 for k in range(1,38):
  for m in range(1,(5*k+1)//2+3):
   expected=sum(1<<c for c in range(m+1)if ok(k,m,c));assert reach[k,m]==expected,(k,m,reach[k,m],expected);n+=bool(expected)
 assert all(reach[12,25]>>c&1 for c in (15,18,20))and reach[12,30]==(1<<31)-1
 return eq,base,reach,n
def build(k,m,c,Q):
 eq,base,reach,n=Q;assert ok(k,m,c);todo=[(k,m,c)];out=Counter()
 while todo:
  k,m,c=todo.pop()
  if not m:assert not k and not c;continue
  if (k,m,c)in base:out.update(dict(base[k,m,c]));continue
  top=4 if k==1 else 1+(5*k+1)//2
  if m>top:
   cc=min(c,top);a=c-cc;b=m-top-a;assert a>=0 and b>=0
   for z,n0 in ((base[0,1,1],a),(base[0,1,0],b)):
    for mask,w in z:out[mask]+=w*n0
   todo.append((k,top,cc));continue
  if k<=37:
   if k==0 and m==1 and c in(0,1):out.update(dict(base[k,m,c]));continue
   term=next(v for v in base if c>=v[2]and (reach.get((k-v[0],m-v[1]),0)>>(c-v[2])&1));todo.extend([term,(k-term[0],m-term[1],c-term[2])]);continue
  s=5*k-2*m;h,C=(25,(15,18,20))if s>=10 else (30,range(31));r=next(j for j in C if ok(k-12,m-h,c-j));todo.extend([(12,h,r),(k-12,m-h,c-r)])
 return {k:v for k,v in out.items()if v}
def validate(k,m,c,z):assert sum(z.values())==m and sum(n for h,n in z.items()if h.bit_count()==8)==c and min(sum(n for h,n in z.items()if h>>i&1)for i in X)>=k
def main():
 Q=prep();eq,base,reach,n=Q;print('PASS',len(eq),'genuine real equations,',len(base),'primitive triples, complete native generating closure for',n,'feasible base pairs through k=37');assert sum(1 for _ in eq)==55 and len(base)==71
 if len(sys.argv)==4:
  k,m,c=map(int,sys.argv[1:]);
  if not ok(k,m,c):print('NO: analytic spectrum excludes',k,m,c);return
  z=build(k,m,c,Q);validate(k,m,c,z);print('YES; [rhs,a1,a2,a3,a4] and multiplicities:');print(json.dumps([[eq[h],v]for h,v in sorted(z.items())]));return
 for k in (1,2,7,25,37,38,39,41,47,60,91,136,253):
  for m in range(max(1,(25*k+11)//12),(5*k+1)//2+5):
   ll,hh=bounds(k,m)
   for c in {ll,ll+1,hh,(ll+hh)//2,hh-1}:
    if ok(k,m,c):validate(k,m,c,build(k,m,c,Q))
 print('PASS constructive recurrence at low, transition and higher parameters; e.g. k=12,m=25 -> cuts',[z for z in range(26)if ok(12,25,z)])
if __name__=='__main__':main()

~~~~~~


<a id="item-157eda2619e3"></a>

### astra_max_plane/four_catalan_double.py

~~~~~~py
#!/usr/bin/env python3
"""Exact reduction for deficiency two; first quick full-column minors modulo the indicated prime."""
import sys,time,itertools,math,functools
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from four_catalan_jets import parts,cat
from four_catalan_fast import P
def exactparts(n,t,lo):
 if n==0:
  if not t:yield ()
 elif n==1:
  if t>=lo:yield(t,)
 else:
  for a in range(lo,t//n+1):
   for tail in exactparts(n-1,t-a,a):yield(a,)+tail
def matrix(k,p=P,keep_mod=True):
 L=k-1;cap=L-10;sh=sorted(parts(4,cap),key=lambda a:(sum(a),a));sp=sorted(parts(4,L-2),key=lambda a:(sum(a),a));ki={a:i for i,a in enumerate(sh)};pi={a:i for i,a in enumerate(sp)}
 g=lcm=math.lcm(*(cat(m-1)for m in range(2,L+1)));bb=[]
 # pp -> coefficients q_alpha = (1-y)^2 R.
 shifts=[(a,(-1)**sum(a)*math.prod(math.comb(2,v)for v in a))for a in itertools.product(range(3),repeat=4)]
 for a in sp:
  gr=defaultdict(int)
  for d,v in shifts:
   b=tuple(x-y for x,y in zip(a,d))
   if min(b)>=0 and sum(b)<=cap:gr[ki[tuple(sorted(b))]]+=v
  bb.append({j:v for j,v in gr.items()if v})
 rows=[]
 for h in (2,3):
  for put in range(h,L+1):
   for l in exactparts(h,put,1):
    for v in exactparts(4-h,L-put,0):
     co=defaultdict(int);pr=tuple(range(1,m+1) for m in l)
     for s in itertools.product(*pr):
      m=sum(s);a=tuple(sorted(tuple(x-y for x,y in zip(l,s))+v));w=(g//cat(m-1))*(2*m-3)*math.prod(cat(z-1) for z in s)
      co[pi[a]]+=w
     rows.append(co)
 if not keep_mod:
  R=[]
  for row in rows:
   rr=defaultdict(int)
   for i,v in row.items():
    for j,c in bb[i].items():rr[j]+=v*c
   gg=math.gcd(*rr.values()) if rr else 0
   if gg:R.append([rr.get(j,0)//gg for j in range(len(sh))])
  return sh,R
 def mat(rs,n):
  rr=[];cc=[];dd=[]
  for i,v in enumerate(rs):
   for j,z in v.items():rr.append(i);cc.append(j);dd.append(z%p)
  return csr_matrix((dd,(rr,cc)),shape=(len(rs),n),dtype=np.int64)
 a=(mat(rows,len(sp))@mat(bb,len(sh))).toarray()%p
 return sh,a
def rank(k,p=P):
 st=time.monotonic();sh,a=matrix(k,p);nr,n=a.shape
 i=0;ps=[]
 for j in list(range(1,n))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not len(r):continue
  ir=i+int(r[0])
  if ir!=i:a[[ir,i]]=a[[i,ir]]
  a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
  if i+1<nr:a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i])%p
  i+=1;ps.append(j)
  if i==nr:break
 st='NO-fullminor' if i==n else ('mod-YES' if 0 not in ps else 'mod-NO-needs-rank-upper')
 print('deficit=2',k,2*k-2,nr,n,i,st,flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):rank(k)

~~~~~~


<a id="item-4a97a656154d"></a>

### astra_max_plane/four_catalan_fast.py

~~~~~~py
#!/usr/bin/env python3
"""Finite-field nonzero minors certify nonexistence when full column rank; p-adically recover a witness when one exists."""
import numpy as np
from math import gcd,isqrt,lcm
from pathlib import Path
import sys,json,time
from four_catalan_jets import solve
P=100003
def rr(x,m):
 b=isqrt(m//2);v,u=m,x;w,y=0,1
 while u>b:
  a=v//u;v,u=u,v-a*u;w,y=y,w-a*y
 if y<0:u,y=-u,-y
 if abs(u)>b or not 0<y<=b or gcd(u,y)!=1 or (x*y-u)%m:return None
 return u,y
def mode(k,sh,rows):
 nr,n=len(rows),len(sh); st=time.monotonic()
 pm=np.array([[x%P for x in row] for row in rows],dtype=np.int64);a=pm.copy(); rowids=list(range(nr)); piv=[];i=0
 for j in list(range(1,n))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not len(r):continue
  ix=i+int(r[0])
  if ix!=i:a[[ix,i]]=a[[i,ix]];rowids[i],rowids[ix]=rowids[ix],rowids[i]
  v=pow(int(a[i,j]),-1,P);a[i]=a[i]*v%P
  if i+1<nr:a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i])%P
  piv.append(j);i+=1
  if i==nr:break
 if len(piv)==n:
  print(k,2*k-1,'NO-fullminor',nr,n,len(piv),round(time.monotonic()-st,2),flush=True);return False
 if 0 in piv:
  print(k,2*k-1,'mod-NO-nonfull; need rigorous characteristic-zero rank upper',nr,n,len(piv),flush=True);return False
 print(k,2*k-1,'mod-YES under consideration',nr,n,len(piv),round(time.monotonic()-st,2),flush=True)
 if '--lift' not in sys.argv:return True
 sel=rowids[:i];A=np.array([[rows[t][j] for j in piv] for t in sel],dtype=object);b=np.array([-rows[t][0] for t in sel],dtype=object)
 mat=pm[sel][:,piv].copy();B=np.eye(i,dtype=np.int64)
 for j in range(i):
  h=np.flatnonzero(mat[j:,j]);assert len(h); t=j+int(h[0])
  if j!=t:mat[[j,t]]=mat[[t,j]];B[[j,t]]=B[[t,j]]
  t=pow(int(mat[j,j]),-1,P);mat[j]=mat[j]*t%P;B[j]=B[j]*t%P
  c=mat[:,j].copy();c[j]=0;mat=(mat-c[:,None]*mat[j])%P;B=(B-c[:,None]*B[j])%P
 assert np.array_equal(mat,np.eye(i,dtype=np.int64))
 z=[0]*i;m=1;res=b.copy();stage=1;Ast=zip(*A);max_steps=1500
 for step in range(1,max_steps+1):
  d=B@np.asarray(res%P,dtype=np.int64)%P;dx=[int(x)for x in d];z=[x+m*y for x,y in zip(z,dx)]
  res=(res-A@np.array(dx,dtype=object))//P;m*=P
  if step<stage:continue
  stage=max(step+1,step*5//4);R=[rr(x,m) for x in z]
  if any(x is None for x in R):continue
  den=lcm(*(f[1]for f in R));xx=[0]*n;xx[0]=den
  for j,f in zip(piv,R):xx[j]=f[0]*(den//f[1])
  if any(sum(t*w for t,w in zip(row,xx))for row in rows):continue
  f=Path(__file__).parent/'certificate_examples'/f'catalan_four_k{k}_D{2*k-1}.json'
  f.write_text(json.dumps(dict(n=4,k=k,D=2*k-1,normalization=den,catalan_R=[(a,c)for a,c in zip(sh,xx) if c]),separators=(',',':'))+'\n')
  print(k,'EXACT-yes',round(time.monotonic()-st,2),step,'digits',len(str(den)),'terms',sum(bool(x)for x in xx),flush=True);return True
 print(k,'p-adic deadline; not a certificate',flush=True);return False
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  if solve(k,mode=mode) and '--first' in sys.argv:break

~~~~~~


<a id="item-9ef4f541a968"></a>

### astra_max_plane/four_catalan_jets.py

~~~~~~py
#!/usr/bin/env python3
"""Exact n=4 degree 2k-1 test via Catalan star elimination. Rational equations, not a floating solver."""
from pathlib import Path
from math import comb,lcm,gcd
from functools import lru_cache
from itertools import product,permutations,combinations
from fractions import Fraction as F
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix as DM
from sympy import ZZ
import sys,json,time
def parts(n,t,lo=0):
 if not n:yield ();return
 for x in range(lo,t//n+1):
  for y in parts(n-1,t-x,x):yield (x,)+y
@lru_cache(None)
def cat(r):return comb(2*r,r)//(r+1)
masks=[(d,(-1)**sum(d)) for d in product(range(2),repeat=4)]
def solve(k,save=True,mode=None):
 L=k-1; cap=L-6
 if cap<0:print(k,'FAIL degree cap',flush=True);return False
 shapes=sorted(parts(4,cap),key=lambda a:(sum(a),a));ix={a:i for i,a in enumerate(shapes)};rows=[]
 den=lcm(*(cat(r)for r in range(1,L)));weights=[den//cat(m-1) for m in range(2,L+1)]
 for i in range(1,L//2+1):
  for j in range(i,L-i+1):
   rem=L-i-j
   for t in range(rem//2+1):
    v=(i,j,t,rem-t);row=defaultdict(int)
    for r in range(1,i+1):
     for s in range(1,j+1):
      a=(i-r,j-s,v[2],v[3]);w=cat(r-1)*cat(s-1)*weights[r+s-2]
      for dm,sg in masks:
       b=tuple(x-y for x,y in zip(a,dm))
       if min(b)<0 or sum(b)>cap:continue
       row[ix[tuple(sorted(b))]]+=sg*w
    if any(row.values()):
     g=gcd(*row.values());rows.append([row.get(x,0)//g for x in range(len(shapes))])
 N=len(shapes);start=time.monotonic()
 if not rows:rows=[[0]*N]
 if mode is not None:return mode(k,shapes,rows)
 A=DM.from_list([r+[0] for r in rows]+[[1]+[0]*(N-1)+[1]],ZZ).to_sparse();R,d,piv=A.rref_den(method='FF')
 if N in piv:print(k,2*k-1,'NO',len(rows),N,len(piv)-1,round(time.monotonic()-start,3),flush=True);return False
 sm=R.to_dok();x=[0]*N
 for i,j in enumerate(piv):x[j]=int(sm.get((i,N),0))
 g=gcd(int(d),*x);dd=int(d)//g;x=[b//g for b in x]
 if dd<0:dd=-dd;x=[-a for a in x]
 assert x[0]==dd and all(not sum(v*z for v,z in zip(row,x)) for row in rows)
 print(k,2*k-1,'YES',len(rows),N,len(piv),round(time.monotonic()-start,3),'terms',sum(bool(a) for a in x),flush=True)
 if save:
  jc=dict(n=4,k=k,D=2*k-1,normalization=dd,catalan_R=[(a,c) for a,c in zip(shapes,x) if c])
  p=Path(__file__).parent/'certificate_examples'/f'catalan_four_k{k}_D{2*k-1}.json';p.write_text(json.dumps(jc,separators=(',',':'))+'\n')
 return True
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  if solve(k) and '--first' in sys.argv:break

~~~~~~


<a id="item-55b796d5ebf0"></a>

### astra_max_plane/four_catalan_third.py

~~~~~~py
"""n=4, D=2k-3. Sample univariate evaluations, with exact mod-p minors.
No positive assertion for modular consistency. In-place uint8 rank and exact FP32 GEMM."""
from itertools import permutations,combinations
from math import comb
import sys,random,time,resource
import numpy as np
from verify_second_gap_by_values import partition
def compact_full(A,p,blk=96):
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
  for s in range(o+b,m,384):
   e=min(s+384,m);L=(A[s:e,o:o+b].astype(np.float32)@iv).astype(np.int32)%p
   C=(L.astype(np.float32)@top).astype(np.int32)
   A[s:e,o+b:]=(A[s:e,o+b:].astype(np.int32)-C)%p
  if (o//blk)%20==0:print('pivots',o+b,'of',n,flush=True)
 return True,n
def run(k,p,ns):
 st=time.monotonic();L=k-1;cap=L-11;assert all(p%i for i in range(2,int(p**.5)+1)) and p>2*L and p<256
 sh=[v for d in range(cap+1) for v in partition(d,4)]
 sizes=np.array([sum(x) for x in sh],dtype=np.int32);exps=[];beg=[]
 for s in sh:beg.append(len(exps));exps.extend(sorted(set(permutations(s))))
 exps=np.array(exps,dtype=np.uint8);beg=np.array(beg);n=len(sh)
 cat=[comb(2*i,i)//(i+1)%p for i in range(L+1)]
 c=np.array([0]+[-2*cat[i-1]%p for i in range(1,L+1)],dtype=np.int32)
 rr=np.array([0,0]+[((2*i-3)*pow(cat[i-1],-1,p))%p for i in range(2,L+1)],dtype=np.int32)
 A=np.empty((17*ns,n),dtype=np.uint8);rng=random.Random(142352951);row=0
 for it in range(ns):
  s=[rng.randrange(1,p) for _ in range(4)]
  powers=np.array([[pow(x,j,p) for j in range(L+1)] for x in s],dtype=np.int32)
  v=np.ones(len(exps),dtype=np.int32)
  for j in range(4):v=v*powers[j,exps[:,j]]%p
  val=np.add.reduceat(v,beg)%p
  e=np.array([1],dtype=np.int32)
  for x in s:e=np.convolve(e,np.array([1,-2*x,x*x%p],dtype=np.int32))%p
  series={():np.array([1]+[0]*L,dtype=np.int32)}
  def fun(T):
   if T not in series:series[T]=np.convolve(fun(T[:-1]),c*powers[T[-1]]%p)[:L+1]%p
   return series[T]
  for h in (2,3,4):
   for T in combinations(range(4),h):
    z=fun(T)
    for off in range(2 if h==2 else 1):
     mom=z if not off else np.concatenate(([0],z[:-1]))
     weights=np.convolve(e,mom*rr%p)[:L+1]%p
     A[row]=val*weights[L-sizes]%p;row+=1
 assert row==len(A)
 print('k,D,p,size',k,2*k-3,p,A.shape,'generation',round(time.monotonic()-st,2),'rss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 ok,r=compact_full(A,p)
 print('k',k,'D',2*k-3,'full minor',ok,'pivots',r,'time',round(time.monotonic()-st,2),'RSS MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-9171c11944ba"></a>

### astra_max_plane/four_double_boundary.py

~~~~~~py
"""Very tight harmonic edge of the four-dimensional two-price frontier: native unit rows only with fixed marked true excess; accepted positive witness recounted at every original point."""
from four_truecuts import *
from itertools import combinations_with_replacement,combinations,permutations
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
import json,sys,os
def run(od):
 od=Path(od);od.mkdir(exist_ok=True,parents=True);seed=(-2,1,1,1,1);fn=lambda a:sum(1<<s for s in pts if sum(a[i]for i in range(5)if s>>i&1)==1)
 stars=set(map(fn,permutations(seed)));C0=sorted(cut+sum(neg,[])+list(stars));A=np.array([[(h>>v)&1 for h in C0]for v in pts]+[[1]*len(C0),[int(h in cut)for h in C0]]);F=csc_matrix(A);pair=lambda i,j:min(31^((1<<i)|(1<<j)),(1<<i)|(1<<j));print('three classes',len(C0),len(stars))
 for k,m,ets in [(10,21,[(pair(0,1),pair(0,1)),(pair(0,1),pair(0,2)),(pair(0,1),pair(2,3))]),(11,23,[(pair(0,1),)])]:
  for c in range((15*k+(2 if k==10 else 3)-6*m)//2+1,m+1):
   W=None
   for e in ets:
    d=np.array([k+e.count(v)for v in pts]+[m,c]);z=milp(np.zeros(len(C0)),integrality=np.ones(len(C0)),bounds=Bounds(0,np.full(len(C0),m)),constraints=LinearConstraint(F,d,d),options={'time_limit':10,'mip_rel_gap':0,'threads':1})
    if z.x is not None:
     x=np.rint(z.x).astype(int);assert min(x)>=0 and np.array_equal(A@x,d);W={h:int(v)for v,h in zip(x,C0)if v};break
   print(k,m,c,bool(W),flush=True)
   if W:(od/f'k{k}-m{m}-c{c}.json').write_text(json.dumps(W,separators=(',',':')));break
if __name__=='__main__':run(sys.argv[1])

~~~~~~


<a id="item-5b07bd947dc2"></a>

### astra_max_plane/four_double_dense.py

~~~~~~py
"""Small-shell exact all-real Fourier signatures for the 4D joint sharp frontier. An optimizer can propose bulk dense rows; each written positive certificate is verified in integers. No negative MIP is used as proof."""
from four_truecuts import *
from functools import cache
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
import json,os,sys
from math import ceil
beta=(0,5,4,3,2,3);dense=cut+six
A=np.array([[(h>>s)&1 for h in dense]for s in pts]+[[1]*len(dense),[h in cut for h in dense]],dtype=int);perms=list(__import__('itertools').permutations(range(5)))
P5=[tuple(min(y:=sum(1<<p[i]for i in range(5)if s>>i&1),31^y)for s in range(16)) for p in perms]
@cache
def rows(k,u):
 sm=[h for h in small if 6-h.bit_count()<=u and h];r0=6*np.ones(5,dtype=int);mats=[np.array(sg[s])for s in pts];out=[];orb=set();ap={h:tuple(sorted((sum(1<<p[s]for s in pts if h>>s&1))for p in P5))for h in sm}
 @cache
 def eh(n):
  D=defaultdict(list)
  for T in combinations_with_replacement(pts,n):
   ch=(sum((mats[s-1]for s in T),start=np.zeros(5,dtype=int))%6).tolist();D[tuple(ch)].append(T)
  return D
 def go(R,l,rest,fee):
  ww=k+sum((np.array(wt[h])for h in R),start=np.zeros(5,dtype=int))
  for T in eh(rest).get(tuple(ww%6),[]):
   K=(R,T)
   if K in orb:continue
   out.append(K)
   for p in P5:
    RR=tuple(sorted(sum(1<<p[s]for s in pts if h>>s&1) for h in R));TT=tuple(sorted(p[s] for s in T));orb.add((RR,TT))
  for j in range(l,len(sm)):
   h=sm[j];z=6-h.bit_count()
   if z<=rest:go(tuple(sorted(R+(h,))),j,rest-z,fee+z)
 go((),0,u,0);print('shell',k,u,'orbits',len(out),flush=True);return out
from collections import defaultdict
def solver(k,m,c,s0,e,sec):
 s=np.array([k+e.count(v)-sum(h>>v&1 for h in s0)for v in pts]+[m-len(s0),c],dtype=int);F=csc_matrix(A);res=milp(np.zeros(len(dense)),integrality=np.ones(len(dense)),bounds=Bounds(0,np.full(len(dense),m)),constraints=LinearConstraint(F,s,s),options={'time_limit':sec,'mip_rel_gap':0,'threads':1})
 if res.x is None:return
 x=np.rint(res.x).astype(int);assert np.array_equal(A@x,s)and min(x)>=0;C=Counter(s0)
 for v,h in zip(x,dense):
  if v:C[h]+=int(v)
 return C
def run(out,ks,sec):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 for k in ks:
  d=beta[k%6];lo=(25*k+11)//12;hi=(15*k+d)//6
  for m in range(lo,hi+2):
   c=max(0,(15*k+d-6*m+1)//2);f=out/f'k{k}-m{m}-c{c}.json'
   if f.exists():continue
   u=6*m+2*c-15*k;ok=0;n=0
   if u>5: # Here c=0 one above cutoff; first try superposition of any previously certified c=0 base + one actual noncut.
    uf=out/f'k{k}-m{m-1}-c0.json'
    if uf.exists():
     w=Counter({int(i):v for i,v in json.loads(uf.read_text()).items()});w[22]+=0;w[six[0]]+=1;f.write_text(json.dumps({str(i):v for i,v in w.items()if v},separators=(',',':')));continue
    print('wide',k,m,c,flush=True);continue
   for s0,e in rows(k%6,u):
    w0=np.array([k]*5)+sum((np.array(wt[h])for h in s0),start=np.zeros(5,dtype=int))-sum((np.array(sg[s])for s in e),start=np.zeros(5,dtype=int));assert np.all(w0%6==0);z=m-len(s0)-c-sum(w0//6)
    if z<0 or z%2 or sum(np.maximum(-(w0//6),0))>z//2:continue
    n+=1;W=solver(k,m,c,s0,e,sec)
    if W:f.write_text(json.dumps(W,separators=(',',':')));ok=1;break
   print('case',k,m,c,ok,'trials',n,flush=True)
if __name__=='__main__':run(sys.argv[1],map(int,sys.argv[3:]),float(sys.argv[2]))

~~~~~~


<a id="item-3cf3beede510"></a>

### astra_max_plane/four_double_fetch.py

~~~~~~py
"""Construct small two-resource witnesses; only original exact incidence recount is positive, no solver NO is a proof. Rebuild s/c/period cells for subsequent complete residue analysis."""
from four_truecuts import *
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
from pathlib import Path
import json,os
xs0=np.array([[(h>>s)&1 for h in D]for s in pts]);cost=np.array([h in cut for h in D],dtype=int);z=np.ones(len(D));full=np.vstack([xs0,z,cost]);beta=(0,5,4,3,2,3)
def find(k,m,c,sec=2):
 slack=6*m+2*c-15*k;ix=[j for j,h in enumerate(D)if h in cut or 6-h.bit_count()<=slack];a=full[:,ix];res=milp(np.zeros(len(ix)),integrality=np.ones(len(ix)),bounds=Bounds(0,np.full(len(ix),m)),constraints=LinearConstraint(csc_matrix(a),[k]*15+[m,c],[np.inf]*15+[m,c]),options={'time_limit':sec,'mip_rel_gap':0,'threads':1});r=res.x
 if r is None:return None
 v=np.rint(r).astype(int);assert min(v)>=0 and min(a[:15]@v)>=k and a[15]@v==m and a[16]@v==c;return {str(D[j]):int(x)for x,j in zip(v,ix)if x}
def main(out,ks,sec):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 for k in ks:
  d=beta[k%6];m0=(25*k+11)//12;hi=(15*k+d)//6
  for m in range(m0,hi+2):
   c=max(0,(15*k+d-6*m+1)//2);f=out/f'k{k}-m{m}-c{c}.json'
   if f.exists():continue
   w=find(k,m,c,sec)
   if w:f.write_text(json.dumps(w,separators=(',',':')))
   print(k,m,c,'yes' if w else 'open',flush=True)
if __name__=='__main__':main(sys.argv[1],map(int,sys.argv[3:]),float(sys.argv[2]))

~~~~~~


<a id="item-5c20c149d7f9"></a>

### astra_max_plane/four_double_verify.py

~~~~~~py
"""Sharp lower actual-cut frontier for EVERY feasible 4D resource pair (k,m). No optimizer calls. Verifies each primitive integer equation on every original point, both harmonic congruence defects, and the finite interval induction parameters."""
from four_truecuts import *
from four_modular_capacity import audit as scalar_audit
from itertools import product
import json
Q=P/'certificate_examples/four_complete_cut_frontier.json'
beta=(0,5,4,3,2,3)
def c0(k,m):return max(0,(15*k+beta[k%6]-6*m)//2)
def lo(k):return (25*k+11)//12
def hi(k):return (15*k+beta[k%6])//6
def pred(k,m):return c0(k,m)+(2 if k%12==10 and m==lo(k)else 1 if k%12==11 and m==lo(k)else 0)
def make(folder):
 src=Path(folder);bases={};used=set()
 for k in range(2,14):
  for m in range(lo(k),hi(k)+1+int((15*k+beta[k%6])%6!=0)):
   d=json.loads((src/f'k{k}-m{m}-c{pred(k,m)}.json').read_text());L=[(int(s),int(n))for s,n in d.items()];bases[f'{k},{m}']=L;used|={h for h,n in L if n}
 # Independent parseable native equation for every column mask, small integer normals searched in increasing coefficient height.
 allX=np.array([[(s>>i)&1 for i in range(4)]for s in pts]);eq={}
 for w in range(1,8):
  E=np.array(list(product(range(-w,w+1),repeat=4)),dtype='int32');dd=allX@E.T
  for b in range(1,w+1):
   masks=(np.array([1<<s for s in pts])@(dd==b)).tolist()
   for n,h in enumerate(masks):
    if h in used and h not in eq:eq[h]=[b,*map(int,E[n])]
  if used==set(eq):break
 assert used==set(eq);Q.write_text(json.dumps({'note':'sheet count, actual-cut joint optimum; vertex s is binary x in 1..15; each basis value is [native-mask,multiplicity]','equations':eq,'bases':bases},separators=(',',':'))+'\n')
def verify():
 J=json.loads(Q.read_text());eq={}
 for s,v in J['equations'].items():
  h=int(s);b,*a=v;assert b!=0 and h==sum(1<<x for x in pts if sum(a[i]for i in range(4)if x>>i&1)==b)and h in D;eq[h]=v
 wi={s:3 if min(s.bit_count(),5-s.bit_count())==1 else 1 for s in pts};cc={h:sum(v for s,v in wi.items()if h>>s&1) for h in D};unit={h for h,x in cc.items()if x==12};assert max(cc.values())==12 and max(x for x in cc.values()if x!=12)<=9
 def mask(v):return sum(1<<s for s in pts if sum(v[i]for i in range(4)if s>>i&1)==1)
 from itertools import permutations
 cu={mask(v)for v in permutations((1,1,0,0,0))};AA={mask(v)for v in permutations((-1,0,1,1,1))};SS={mask(v)for v in permutations((-2,1,1,1,1))};assert len(cu)==10 and len(AA)==20 and len(SS)==5 and cu|AA|SS==unit
 B={}
 for z,S in J['bases'].items():
  k,m=map(int,z.split(','));cov=np.zeros(15,dtype=int);n=c=0
  for h,v in S:
   assert v>0 and h in eq and h in D;n+=v;c+=v*(h in cut);cov+=v*np.array([h>>s&1 for s in pts])
  assert n==m and min(cov)>=k and c==pred(k,m),(k,m,n,c,dict(Counter(cov)));B[k,m]=c
 for k in range(2,14):
  assert all((k,m)in B for m in range(lo(k),hi(k)+1))
  assert B[k,hi(k)+int((15*k+beta[k%6])%6!=0)]==0
 assert all(B[12,m]==90-3*m for m in range(25,31))
 print('PASS all 4D two-parameter seeds:',len(B),'native k,m pairs;',len(eq),'primitive integer equations; both boundary penalties',B[10,21]-c0(10,21),B[11,23]-c0(11,23),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:make(sys.argv[1])
 scalar_audit();verify()

~~~~~~


<a id="item-7ad1a2ad27db"></a>

### astra_max_plane/four_hermite_dominance.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <unordered_map>
#include <queue>
using namespace std;
using A=array<int,4>;
int key(A a){return a[0]+(a[1]<<7)+(a[2]<<14)+(a[3]<<21);}
struct F{struct E{int v,c,rev;};vector<vector<E>>g;vector<int> l,j;F(int N):g(N),l(N),j(N){};void edge(int u,int v,int c){g[u].push_back({v,c,(int)g[v].size()});g[v].push_back({u,0,(int)g[u].size()-1});} int dfs(int u,int t,int cap){if(!cap||u==t)return cap;for(int&i=j[u];i<(int)g[u].size();++i){auto &e=g[u][i];if(e.c&&l[e.v]==l[u]+1){int z=dfs(e.v,t,min(cap,e.c));if(z){e.c-=z;g[e.v][e.rev].c+=z;return z;}}}return 0;}int flow(int s,int t){int r=0;for(;;){fill(l.begin(),l.end(),-1);queue<int>q;q.push(s);l[s]=0;while(!q.empty()){int u=q.front();q.pop();for(auto&e:g[u])if(e.c&&l[e.v]<0)l[e.v]=l[u]+1,q.push(e.v);}if(l[t]<0)return r;fill(j.begin(),j.end(),0);while(int x=dfs(s,t,1e9))r+=x;}}};
void run(int a,int b,int D){vector<A> v;unordered_map<int,int>ix;for(int x=0;x*2<=D;x++)for(int y=0;x*2+y*3<=D;y++)for(int z=0;x*2+y*3+z*4<=D;z++)for(int w=0;2*x+3*y+4*z+5*w<=D;w++){A h={x,y,z,w};ix[key(h)]=v.size();v.push_back(h);}int N=v.size(),s=N,t=N+1,ns=0,nt=0;F f(N+2);for(int j=0;j<N;++j){auto h=v[j];int ra=h[0]+2*h[1]+3*h[2]+4*h[3],rb=h[0]+2*h[1]+2*h[2]+3*h[3];if(ra>=a)f.edge(s,j,1),++ns;if(rb<b)f.edge(j,t,1),++nt;for(int i=0;i<4;++i)if(h[i]){auto z=h;--z[i];if(i)++z[i-1];f.edge(j,ix[key(z)],1000000);}}int m=f.flow(s,t);cout<<a<<' '<<b<<' '<<D<<": states "<<N<<", sources "<<ns<<", usable sinks "<<nt<<", unmatched "<<ns-m<<endl;}
int main(int argc,char**v){int k=argc>1?atoi(v[1]):79,c=argc>2?atoi(v[2]):4;for(int r=c;r<=min(k/6,(2*k-c)/10);++r)run(k-4*r,k-6*r,2*k-c-10*r);return 0;}

~~~~~~


<a id="item-e19de70cb526"></a>

### astra_max_plane/four_max_cut_verify.py

~~~~~~py
"""Certify the full upper frontier of actual cut counts for any four-dimensional Boolean cover. Python stdlib, integer arithmetic only. No MIP/LP or solver infeasibility claim in this proof."""
from itertools import combinations as comb,combinations_with_replacement as cwr,permutations
import json
from pathlib import Path
P=Path(__file__).resolve().parent; E=list(comb(range(5),2)); V=[(i,) for i in range(5)]+E; Z=list(permutations(range(5),2));
def bound(k,m):
 u=min(m,2*m-(5*k+1)//2)
 if 12*m-25*k==1:return u-1-(k==11)
 return u-int((k,m)in {(7,15),(9,19),(21,44)})
def check(k,m,r):
 assert all(len(a)==5 and sum(a)==2 and type(n)is int and n>0 for a,n in r)
 assert sum(n for a,n in r)==m and min(sum(n for a,n in r if sum(a[i]for i in v)==1)for v in V)>=k
 cut=sum(n for a,n in r if sorted(a)==[0,0,0,1,1]);assert cut==bound(k,m),(k,m,cut,bound(k,m));return cut

def tiny(k,m,loss):
 # Only used in exceptional attainment cases for which the elementary dominance proof applies.
 c=2*m-(5*k+1)//2-loss;t=12*m-25*k;pats=0
 for h in range(t//3+1):
  a=4*m-2*c-5*k-h;p=m-c-a
  if a<0 or p<0:continue
  for ex in cwr(range(5),h):
   si=[ex.count(i)for i in range(5)]
   for el in cwr(range(10),t-3*h):
    l=[el.count(i)for i in range(10)];D=[sum(x for x,e in zip(l,E)if i in e)for i in range(5)]
    for zz in cwr(Z,a):
     pair=[sum(z in e and v not in e for z,v in zz)for e in E];A=[sum(i not in x for x in zz)for i in range(5)];dx=[4*k-2*c+D[i]-sum(x for x,e in zip(pair,E)if i in e)for i in range(5)];pr=[dx[i]+p+A[i]-k-si[i]for i in range(5)];xe=[dx[i]+dx[j]+u-k-v for (i,j),u,v in zip(E,pair,l)];pats+=1
     if min(pr)>=0 and min(xe)>=0 and all(x%2==0 for x in xe):raise AssertionError(('Unexpected lift',k,m,c,si,l,zz,xe,pr))
 print('NO',k,m,'cuts',c,'all labelled low excess patterns',pats)

def main():
 rr=json.loads((P/'certificate_examples/four_max_cuts_frontier.json').read_text());B={tuple(map(int,km.split(','))):r for km,r in rr.items()};print('positive seeds',[(k,m,check(k,m,r))for (k,m),r in B.items()]);
 assert set(B)=={(11,23),(23,48),(13,28),(9,19),(33,69),(11,24),(7,15),(19,40),(9,20)}|{(12-i,25-2*i)for i in [2,4,6,7,8,9]}
 for k,m,loss in [(11,23,1),(9,19,0),(21,44,0),(7,15,0)]:tiny(k,m,loss)
 # Integer checks of periods and t=0 seed, all-cut constructions.
 C=[(tuple(int(i in e)for i in range(5)),1)for e in E];S=[(tuple(-2 if j==i else 1 for j in range(5)),1)for i in range(5)]
 check(12,25,[(a,2)for a,n in C]+S);check(2,5,[C[j]for j,e in enumerate(E)if (e[1]-e[0])in (1,4)])
 cyc=[C[j]for j,e in enumerate(E)if e[1]-e[0]in (1,4)];chs=[C[E.index(e)]for e in [(0,2),(2,4),(1,3)]];check(3,8,cyc+chs);print('PASS all thresholds/NOs, two periods, all-cut 3-base')
if __name__=='__main__':main()

~~~~~~


<a id="item-85f315499ed2"></a>

### astra_max_plane/four_modular_capacity.py

~~~~~~py
"""Sharp weighted cost for any real unpunctured-at-nonzero k-cover in dimension four; recompute finite native Fourier residues and verify constructive periods on all 15 points."""
from four_truecuts import *
import json
def audit():
 from itertools import combinations_with_replacement as cw
 penalty=(0,5,4,3,2,3);stats={}
 for k,lb in enumerate(penalty):
  for u in range(k%2,lb,2):
   # At low slack u<=3, if a noncut is small its cardinality is 3 or 4; at most one such paid row.
   options=[()] + [(h,)for h in D if h not in cut and h.bit_count()<6 and 6-h.bit_count()<=u]
   n=0;surv=0
   for S in options:
    v=u-sum(6-h.bit_count()for h in S);x=sum((np.array(wt[h])for h in S),start=np.zeros(5,dtype=int))+k
    if v:
     ix=np.array(list(cw(range(15),v)),dtype=int);cover=np.array([sg[h]for h in pts])[ix].sum(axis=1);n+=len(cover);surv+=int(np.all((cover-x)%6==0,axis=1).sum())
    else:n+=1;surv+=int(not np.any(x%6))
   assert not surv,(k,u,surv);stats[k,u]=n
 print('finite forbidden target resources by k mod6 and slack',stats)
 js=json.loads((P/'certificate_examples/four_weighted_cost_period.json').read_text())
 for k,rows in js.items():
  k=int(k);cov=[0]*16;c=m=0
  for r in rows:
   den,a,b=r['den'],r['a'],r['mult'];hit=[s for s in pts if sum(a[i]for i in range(4)if s>>i&1)==den];h=sum(1<<s for s in hit);assert h in D and den and b>0;c+=int(h in cut)*b;m+=b
   for s in hit:cov[s]+=b
  delta=(9 if k==1 else penalty[k%6]);assert min(cov[1:])>=k and 6*m+2*c==15*k+delta;print('exact base',k,m,c,delta)
 assert set(map(int,js))==set(range(1,8));print('PASS full periodic upper and sharp all-k modular resource')
if __name__=='__main__':audit()

~~~~~~


<a id="item-2f42fcdf3104"></a>

### astra_max_plane/four_noncut_base.py

~~~~~~py
"""Small no-cut endpoint constructors, arbitrary real. Nonmaximalized noncuts may safely be increased to an inclusion-maximal noncut (not to a cut)."""
from four_truecuts import *
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import csc_matrix
import json,sys
def test(k,m,od):
 allowed=sorted(v for v in D if v not in cut and not any(v!=h and(h&v)==v for h in D if h not in cut));A=np.array([[(h>>v)&1 for h in allowed]for v in pts]+[[1]*len(allowed)]);print('maximal among noncuts',len(allowed),flush=True)
 for sec in [3,10,40]:
  z=milp(np.zeros(len(allowed)),integrality=np.ones(len(allowed)),bounds=Bounds(0,m),constraints=LinearConstraint(csc_matrix(A),[k]*15+[m],[np.inf]*15+[m]),options={'threads':1,'mip_rel_gap':0,'time_limit':sec})
  if z.x is not None:
   x=np.rint(z.x).astype(int);assert min(x)>=0 and min(A[:15]@x)>=k and sum(x)==m;W={str(h):int(v)for v,h in zip(x,allowed)if v};Path(od,f'k{k}-m{m}-c0.json').write_text(json.dumps(W,separators=(',',':')));print(k,m,'native YES',flush=True);return
  print(k,m,'open',z.message,flush=True)
if __name__=='__main__':test(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

~~~~~~


<a id="item-08096c2ef099"></a>

### astra_max_plane/four_parity_support.py

~~~~~~py
"""Enumerate all raw S5 monomial orbits and the exact necessary lower-dimensional support cuts."""
import itertools,sys
from itertools import combinations
def partitions(n,N,lo=0):
 if N==1:
  if n>=lo:yield (n,)
  return
 for j in range(lo,n//N+1):
  for u in partitions(n-j,N-1,j):yield (j,)+u
def ok(u,r):
 s=sum(j%2 for j in u)
 for l,C in [(2,1),(3,3),(4,9)]:
  v=sorted(x+C*(x%2) for x in u)
  if sum(v[:l])<C*(r+s):return False
 return True
if __name__=='__main__':
 k,D=map(int,sys.argv[1:]);n=[0]*6;a=n.copy()
 for u in partitions(D,5):
  t=sum(v%2 for v in u);n[t]+=1
  if ok(u,2*k-D):a[t]+=1
 print('D,k',D,k,'raw parities totals',n,'survivors',a)

~~~~~~


<a id="item-ec47cd8a3de8"></a>

### astra_max_plane/four_truecuts.py

~~~~~~py
"""Exact minimum number of actual cuts in a 16-row sevenfold 4-cube cover, with explicit 15-point verification and compact exhaustive upper construction."""
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from collections import Counter
import sys,numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'astra_cube6/small'));from all_realisable_four import C,xs
N=5;pts=list(range(1,16));D=[sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1)for h in C];assert len(set(D))==421
cut=sorted(h for h in D if h.bit_count()==8);six=sorted(h for h in D if h.bit_count()==6);small=sorted(h for h in D if h.bit_count()<6);Q=[v for v in range(32)if v.bit_count()==4]
def fw(h):return tuple(sum((-1)**((v&f).bit_count()%2)for v in pts if h>>v&1)for f in Q)
wt={m:fw(m)for m in D};sg={m:[((-1)**((m&f).bit_count()%2))for f in Q]for m in pts};assert set(wt[m]for m in cut)=={(0,)*5}
pos=[next(h for h in six if wt[h][j]==6)for j in range(5)];neg=[[h for h in six if wt[h][j]==-6]for j in range(5)];assert list(map(len,neg))==[4]*5
def profile_fix(c):
 n=16-c;slack=2*c-9;st=Counter()
 def rec(lo,fee,sel):
  E=slack-fee;m=n-len(sel);f0=np.array([7+sum(wt[h][j]for h in sel)for j in range(5)]);ex=np.array([sg[v]for v in pts],dtype=np.int8)
  if E==0:ee=[((),np.zeros(5,dtype=int))]
  else:
   ix=np.array(list(combinations_with_replacement(range(15),E)),dtype=np.uint8);f6=ex[ix].sum(axis=1);ok=np.flatnonzero(np.all((f6-f0)%6==0,axis=1));ee=((ix[k],f6[k])for k in ok)
  for ii,ww in ee:
   if np.any((ww-f0)%6):continue
   dd=(ww-f0)//6;z=(int(dd.sum())+m)
   if z%2 or z//2<sum(np.maximum(dd,0))or z//2>m:continue
   e=Counter(pts[i]for i in ii);st['marginal']+=1
   yield list(sel),e,z//2,dd
  for k in range(lo,len(small)):
   h=small[k];cost=6-h.bit_count()
   if fee+cost<=slack:yield from rec(k,fee+cost,sel+[h])
 yield from rec(0,0,[])
if __name__=='__main__':
 for c in map(int,sys.argv[1:]):
  z=list(profile_fix(c));print('cut',c,'high-Walsh candidates',len(z),flush=True)
  for s,e,n,d in z[:3]:print(s,e,n,d)

WIT=[1370,5654,5736,10644,10644,15552,21930,23130,26214,34918,43690,49932,49932,61680,61680,65280]
def witness():
 from itertools import permutations
 L={}
 for a in ((0,0,0,1,1),(-1,0,1,1,1),(0,1,1,1,1)):
  for b in set(permutations(a)):
   d=sum(b)//2;m=sum(1<<s for s in pts if sum(b[i]for i in range(4)if s>>i&1)==d);L[m]=(d,b)
 assert all(h in L for h in WIT)and len(WIT)==16 and sum(h in cut for h in WIT)==7
 counts=[sum(h>>s&1 for h in WIT)for s in pts];assert min(counts)>=7
 print('planted arithmetic witness: multiplicity histogram',dict(Counter(counts)),flush=True)
 return [{'den':L[h][0],'a':list(L[h][1][:4]),'mult':n}for h,n in sorted(Counter(WIT).items())]
if __name__=='__main__':
 import json
 witness()

~~~~~~


<a id="item-82792e39f94d"></a>

### astra_max_plane/ternary_invariant_search.py

~~~~~~py
'''Search for HWW ternary 3-covers invariant under permutations of m=d-1 labels.
Verified positive candidates only (MILP rejection does not certify global infeasibility).
Try all additive normals uniform on a distinguished subset and on its complement, plus a free last coord. Completeness FOR THESE TYPES ONLY by positive-vertex span extension.
'''
import itertools as I,sys,math,numpy as np,time
from collections import Counter
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from fractions import Fraction
m=int(sys.argv[1]) if len(sys.argv)>1 else 4
tlim=int(sys.argv[2]) if len(sys.argv)>2 else 120
goal=2*m+7
# target group orbit representative, and distinguished subset position
verts=[(u,v,z) for u in range(m+1) for v in range(m+1-u) for z in range(3) if u+v+z]
Vs=np.array(verts); pools=[]; vecs=[]; weights=[]; cache={}
def add(a,b,c,den,h):
 if not den:return
 if den<0:a,b,c,den=(-t for t in (a,b,c,den))
 if not h:a=0
 if not a and h:return # lives in singleton class already
 g=math.gcd(math.gcd(a,b),math.gcd(c,den));a//=g;b//=g;c//=g;den//=g
 if 2*h==m and a<0:return add(-a,b+a,c,den,h)
 key=(a,b,c,den,h)
 if key in cache:return
 cache[key]=None
 # a*distinguished sum + b*entire ordinary sum + c*z=den
 targets=np.array([a*j+b*(u+2*v)+c*z==den for u,v,z in verts for j in range(2*h+1)],dtype=bool).reshape(len(verts),-1)
 hits=(D[h]*targets).sum(axis=1);cost=math.comb(m,h)
 if not any(hits):return
 crit=tuple(hits.tolist()),cost
 if crit in cache:return
 cache[crit]=True;pools.append(key);vecs.append(hits);weights.append(cost)
D={}
for h in range(m//2+1):
 if math.comb(m,h)>goal:break
 M=np.array([[sum(math.comb(u,i)*math.comb(v,l)*math.comb(m-u-v,h-i-l) for i in range(min(h,u)+1) for l in range(min(h-i,v)+1) if 0<=h-i-l<=m-u-v and i+2*l==j) for j in range(2*h+1)] for (u,v,z) in verts]);D[h]=M
 coeff=sorted({(j,u+2*v,z) for idx,(u,v,z) in enumerate(verts) for j in range(2*h+1) if M[idx,j]})
 if h==0:
  for (_,s,z),(_,S,Z) in I.combinations(coeff,2):add(0,Z-z,s-S,s*Z-z*S,h)
 else:
  # (x-y) cross (x-t), then dot x. Python loop only over small compressed compressed triples.
  for i,j in I.combinations(range(len(coeff)),2):
   x,y,z=coeff[i];dx,dy,dz=(u-v for u,v in zip(coeff[j],coeff[i]));
   for X,Y,Z in coeff[j+1:]:
    ex,ey,ez=X-x,Y-y,Z-z
    a,b,c=dy*ez-dz*ey,dz*ex-dx*ez,dx*ey-dy*ex
    add(a,b,c,a*x+b*y+c*z,h)
 print('h',h,'compressed input',len(coeff),'price',math.comb(m,h),'candidates sum',len(pools),flush=True)
w=np.array(weights);A=np.array(vecs,dtype=np.int16).T
# At cost c a column dominated at EVERY point by another single column of cost <=c can be removed.
keep=[]
for j in range(A.shape[1]):
 ids=np.where(w<=w[j])[0];u=ids[np.all(A[:,ids]>=A[:,j,None],axis=0)];
 if not any(i!=j and (w[i]<w[j] or any(A[:,i]>A[:,j])) for i in u):keep.append(j)
A=A[:,keep];w=w[keep];pool=[pools[j] for j in keep];print('maximal/dominance candidates',len(w),'vertices',len(verts),flush=True)
# levels already include all 3^d-1 original points via their G-orbit, not an averaged relaxation
res=milp(w,integrality=np.ones(len(w)),bounds=Bounds(np.zeros(len(w)),np.minimum(3,goal//w)),constraints=[LinearConstraint(csc_matrix(A),np.full(len(verts),3),np.full(len(verts),np.inf)),LinearConstraint(w,-np.inf,goal)], options={'time_limit':tlim,'mip_rel_gap':0,'disp':False})
print('milp status:',res.message,flush=True)
if res.x is not None:
 x=np.rint(res.x).astype(int);size=w@x;assert (A@x>=3).all() and size<=goal
 rows=[]
 for i,xi in enumerate(x):
  if not xi:continue
  a,b,c,den,h=pool[i];print('orbit',pool[i],'copies',xi,flush=True)
  for inds in I.combinations(range(m),h):rows.extend([([b+a*(j in inds) for j in range(m)]+[c],den)]*int(xi))
 count=Counter(sum(sum(a*b for a,b in zip(r,v))==D for r,D in rows) for v in I.product(range(3),repeat=m+1) if any(v))
 assert min(count)>=3 and len(rows)==size;print('EXACT verified',size,count)

~~~~~~


<a id="item-bd9a0a508764"></a>

### astra_max_plane/ternary_plane_exact.py

~~~~~~py
"""Exact native jets on the complex 3×3 torus, in Z[ω], ω²+ω+1=0.
Five-variable real-cube code is not used. Symmetric homogeneous elementary monomials.
"""
import sympy as sp,sys
from itertools import product
from math import gcd
from functools import reduce
from sympy.polys.matrices import DomainMatrix
def prod(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
Z=(0,0);O=(1,0);W=(0,1);W2=(-1,-1)
def add(f,g):
 F=f.copy()
 for t,c in g.items():F[t]=plus(F.get(t,Z),c)
 return {x:y for x,y in F.items()if y!=Z}
def mul(f,g,cap):
 F={}
 for (i,j),a in f.items():
  for (u,v),b in g.items():
   if i+j+u+v>=cap:continue
   s=(i+u,j+v);F[s]=plus(F.get(s,Z),prod(a,b))
 return {x:y for x,y in F.items()if y!=Z}
def matrix(D,ma,mb):
 sh=[(D-2*j-3*l,j,l)for l in range(D//3+1)for j in range((D-3*l)//2+1)]
 stages=[]
 for X,Y,k in [(W,O,ma),(W,W2,mb)]:
  if k<=0:continue
  one={Z:O};x={Z:X,(1,0):O};y={Z:Y,(0,1):O};a=add(add(x,y),one);g=mul(x,y,k);b=add(g,add(x,y));power=[[one] for _ in range(3)]
  for ar,f in zip(power,(a,b,g)):
   for i in range(D):ar.append(mul(ar[-1],f,k))
  cols=[]
  for i,j,l in sh:cols.append(mul(mul(power[0][i],power[1][j],k),power[2][l],k))
  for i in range(k):
   for j in range(k-i):
    for h in [0,1]:stages.append([v.get((i,j),Z)[h]for v in cols])
 M=sp.Matrix(stages) if stages else sp.zeros(0,len(sh));return sh,M
def find(D,ma,mb):
 sh,M=matrix(D,ma,mb);K=DomainMatrix.from_Matrix(M).nullspace().to_Matrix();res=[]
 for row in K.tolist():
  w=sum(x*3**(i+j)for x,(i,j,l)in zip(row,sh))
  if w:res.append((max(abs(x//reduce(gcd,row))for x in row),w,[(p,int(x//reduce(gcd,row))) for p,x in zip(sh,row)if x]))
 print('D,orders,shape,rank,white',D,ma,mb,M.shape,len(sh)-K.rows,bool(res),flush=True)
 if res:print('min coefficients',min(res)[2],flush=True)
 return res
if __name__=='__main__':find(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-f07835af1154"></a>

### astra_max_plane/ternary_small_group_search.py

~~~~~~py
'''Constructive small-alphabet HWW search. Re-check exact all original points for any hit; infeasible or expired optimizer is not a global proof.'''
import itertools as it, math,sys,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
from collections import Counter
n=5;m=int(sys.argv[1]) if len(sys.argv)>1 else 3; seconds=int(sys.argv[2]) if len(sys.argv)>2 else 180
levels=int(sys.argv[3]) if len(sys.argv)>3 else 2
sets={1:[(2,(0,1,2))],2:[(2,(-2,-1,0,1,2))],3:[(2,(-2,-1,0,1,2,3,4)),(3,(-3,0,1,2,3))],4:[(2,(-2,-1,0,1,2)),(3,(-3,-1,0,1,2,3)),(4,(-4,0,1,2,3,4))]}[levels]
V=np.array([v for v in it.product(range(3),repeat=n) if any(v) and all(v[i]<=v[i+1] for i in range(m-1))],dtype=np.int16)
cols=[]; keys=[]; costs=[];seen={}
for den,coeffs in sets:
 for head in it.combinations_with_replacement(coeffs,m):
  perm=set(it.permutations(head));cost=len(perm)
  for tail in it.product(coeffs,repeat=n-m):
   fr=(den,head,tail); rows=np.array([row+tail for row in perm]); hits=(V@rows.T==den).sum(axis=1).astype(np.uint8);h=hits.tobytes()
   if h in seen and costs[seen[h]]<=cost:continue
   seen[h]=len(keys);keys.append(fr);cols.append(hits);costs.append(cost)
A=np.array(cols).T;w=np.array(costs);jids=sorted(seen.values());A=A[:,jids];w=w[jids];keys=[keys[j] for j in jids]
if len(w)<7000:
 keep=[]
 for j in range(A.shape[1]):
  ids=np.where(w<=w[j])[0];u=ids[np.all(A[:,ids]>=A[:,j,None],axis=0)]
  if not any(i!=j and (w[i]<w[j] or any(A[:,i]>A[:,j])) for i in u):keep.append(j)
 A=A[:,keep]; w=w[keep];keys=[keys[i] for i in keep]
print('n,m,levels,pools,reps',n,m,levels,len(w),len(V),flush=True)
res=milp(w,integrality=np.ones(len(w)),bounds=Bounds(np.zeros(len(w)),np.minimum(3,15//w)),constraints=[LinearConstraint(csc_matrix(A),np.full(len(V),3),np.full(len(V),np.inf)),LinearConstraint(w,-np.inf,15)],options={'time_limit':seconds,'mip_rel_gap':0,'disp':False})
print(res.message,flush=True)
if res.x is not None:
 x=np.rint(res.x).astype(int); size=w@x; assert size<=15 and min(A@x)>=3; rows=[]
 for i,v in enumerate(x):
  if not v:continue
  den,head,tail=keys[i];print(den,head,tail,v,flush=True)
  for per in set(it.permutations(head)):rows.extend([(den,per+tail)]*int(v))
 count=Counter(sum(sum(a*b for a,b in zip(r,v))==D for D,r in rows) for v in it.product(range(3),repeat=n) if any(v));assert min(count)>=3 and len(rows)==size;print('Verified',count)

~~~~~~


<a id="item-4ea11d170091"></a>

### astra_max_plane/toric_capped_three.py

~~~~~~py
from itertools import combinations_with_replacement,product
from math import comb
from fractions import Fraction
import sys
from sympy.polys.matrices import DomainMatrix
from sympy import Matrix

def capA(k):
 # 2u,2v,2w sorted. Either all even or all odd, <=k, sum<=2k.
 return [x for x in combinations_with_replacement(range(k+1),3) if len(set(i%2 for i in x))==1 and sum(x)<=2*k]
def run(k):
 D=(11*k+5)//6;goal=3*k-D;A=capA(k);Rs=[]
 for d in range(max(0,goal-1),goal+1):
  ex=[(i,j,h) for h in range(d//3+1) for j in range((d-3*h)//2+1) for i in range(d-3*h-2*j+1)];V=[]
  for v in A:
   w=(sum(v),sum(v[i]*v[j] for i in range(3) for j in range(i)),v[0]*v[1]*v[2]);V.append([w[0]**i*w[1]**j*w[2]**h for i,j,h in ex]);
  dm=lambda z:DomainMatrix.from_Matrix(Matrix(z));r0=dm(V[1:]).rank();r=dm(V).rank();Rs.append((d,r,r0));
 print('k',k,'target D',D,'A orbits',len(A),'dual d,rank,redrank',Rs,'D achieved?',Rs[0][1]==Rs[0][2],flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):run(k)

~~~~~~
