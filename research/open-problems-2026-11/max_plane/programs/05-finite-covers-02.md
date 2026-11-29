# 有限维覆盖与均匀构造：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-6135958b18d9"></a>

### astra_max_plane/seven_small_lsw.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct H{U a,b;int den,c[8];};vector<H>A;mt19937_64 rng;int k,m,steps,cap,cutcap;
int ri(int n){return rng()%n;}int pc(U v){return __builtin_popcountll(v);}
int main(int argc,char**argv){if(argc<7)return 2;k=atoi(argv[1]);m=atoi(argv[2]);rng.seed(atoll(argv[3]));steps=atoi(argv[4]);cutcap=atoi(argv[5]);string prefix=argv[6];H s;while(cin>>s.a>>s.b>>s.den){for(int&i:s.c)cin>>i;A.push_back(s);}int Wp[128]{};int N=A.size();vector<int> t(128),u(N),plane(m);vector<int> pts[10000];vector<bool> cut(N);for(int i=0;i<N;i++){for(int j=1;j<128;j++)if((j<64?A[i].a>>(j):A[i].b>>(j-64))&1)pts[i].push_back(j);cut[i]=pts[i].size()==64;}
auto add=[&](int i,int delta){u[i]+=delta;for(int s:pts[i])t[s]+=delta;};auto def=[&]{int d=0;for(int j=1;j<128;j++)d+=max(0,k-t[j]);return d;};vector<int>bestp;int best=999,stale=0,rc=0;vector<int> taboo(N,-99);
for(int it=0;it<steps;it++){
 if(!it||stale>4000){fill(t.begin(),t.end(),0);fill(u.begin(),u.end(),0);fill(taboo.begin(),taboo.end(),-99);stale=0;rc++; fill(Wp,Wp+128,1); for(int j=0;j<m;j++){int y;if(!bestp.empty()&&ri(3)>0)y=bestp[j];else do{y=ri(N);}while(cut[y]&&u[y]>=cutcap);plane[j]=y;add(y,1);}}
 int ix=ri(m);
 if(it%9){int sz=0,largest=INT_MIN;for(int h=0;h<m;h++){int d=0;for(int j:pts[plane[h]])d-=t[j]<=k?Wp[j]+3:0;d+=ri(3);if(d>largest){largest=d;sz=1;ix=h;}else if(d==largest&&ri(++sz)==0)ix=h;}}
 int old=plane[ix];add(old,-1);U az=0,bz=0,az2=0,bz2=0,aw=0,bw=0,aa=0,bb=0;
 U u0[7]{},u1[7]{}; int strength=1+ri(4);for(int j=1;j<128;j++){U b=U(1)<<(j%64);int h=t[j]; if(h<k){for(int bit=0;bit<7;bit++)if((Wp[j]>>bit)&1)(j<64?u0[bit]:u1[bit])|=b;}if(h<k)(j<64?az:bz)|=b;if(h<k-1)(j<64?az2:bz2)|=b;if(h==k)(j<64?aw:bw)|=b;if(ri(3)==0){if(h<=k)(j<64?aa:bb)|=b;}}
 int high=-1000000,ties=0,y=0;int pz=stale>300?9:14,pw=ri(5);int noise=stale%1000>880?7:1;bool kick=stale>100&&ri(20)==0;
 for(int i=0;i<N;i++){if(i==old||taboo[i]>it||cut[i]&&u[i]>=cutcap)continue;auto a=A[i].a,b=A[i].b;int z=(pc(a&az)+pc(b&bz))*pz+(pc(a&az2)+pc(b&bz2))*strength+(pc(a&aw)+pc(b&bw))*pw+(pc(a&aa)+pc(b&bb))*noise;for(int bit=0;bit<7;bit++)z+=(pc(a&u0[bit])+pc(b&u1[bit]))*(1<<bit)*2;if(kick)z+=ri(80);if(z>high){high=z;ties=1;y=i;}else if(z==high&&ri(++ties)==0)y=i;}
 plane[ix]=y;add(y,1);taboo[old]=it+1+ri(5);int d=def();stale++; if(it%27==26){for(int j=1;j<128;j++)if(t[j]<k)Wp[j]=min(126,Wp[j]+3);if(it%513==512)for(int j=1;j<128;j++)Wp[j]=max(1,(Wp[j]*3)/5);}if(d<best){best=d;bestp=plane;stale=0;cerr<<"new "<<k<<" "<<m<<" "<<it<<" "<<d<<" "<<rc<<"\n";ofstream o(prefix);o<<d<<"\n";for(int i:plane){o<<A[i].den;for(int c:A[i].c)o<<" "<<c;o<<"\n";}if(!d)return 0;}
}
}

~~~~~~


<a id="item-039289c96c0f"></a>

### astra_max_plane/seven_small_repair.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct B{U l,h;int card()const{return __builtin_popcountll(l)+__builtin_popcountll(h);}bool operator==(B x)const{return l==x.l&&h==x.h;}};B operator|(B x,B y){return{x.l|y.l,x.h|y.h};} B operator&(B x,B y){return{x.l&y.l,x.h&y.h};}B operator-(B x,B y){return{x.l&~y.l,x.h&~y.h};}
struct H{B b;int d,a[8];};vector<H>A;int k,m,L;vector<int>fixc,old,removed,stackx,gsol;vector<int>hit[128];vector<char>cut;map<vector<int>,int>ID;long long nodes=0,sub=0;int lim=300000;vector<int>fc;
bool eqcover(const vector<int>&C){for(int p=1;p<128;p++){int z=0;for(int i:C)if(((p<64?A[i].b.l:A[i].b.h)>>(p%64))&1)z++;if(z<k)return false;}return true;}
bool solve(const array<B,10>&T,int r,int hi,int sz){if(++nodes>lim)return false;if(!r)return !T[0].card();B all=T[r-1];const vector<int>*cand=&fc;int idx=-1;for(int j=0;j<128;j++)if(((j<64?all.l:all.h)>>(j%64))&1){if(idx<0||hit[j].size()<hit[idx].size())idx=j;}if(idx>=0)cand=&hit[idx];
 for(int i:*cand){if(i<hi)continue;if(cut[i]&&fixc[i])continue;B b=A[i].b;if((all-b).card())continue;array<B,10>t{};if(r>1){for(int j=0;j<r-1;j++)t[j]=T[j+1]|(T[j]-b);}stackx.push_back(i);fixc[i]++;if(r==1||solve(t,r-1,i,sz+1)){gsol=stackx;return true;}fixc[i]--;stackx.pop_back();if(nodes>lim)return false;}
 return false;}
int main(int ac,char**av){k=atoi(av[1]);m=atoi(av[2]);L=atoi(av[3]);lim=atoi(av[4]);ifstream z(av[5]);int dd;z>>dd;H s;while(cin>>s.b.l>>s.b.h>>s.d){vector<int>key{s.d};for(int&i:s.a){cin>>i;key.push_back(i);}int i=A.size();ID[key]=i;fc.push_back(i);A.push_back(s);cut.push_back(s.b.card()==64);for(int p=1;p<128;p++)if(((p<64?s.b.l:s.b.h)>>(p%64))&1)hit[p].push_back(i);}
 vector<int>q(9);while(z>>q[0]){for(int i=1;i<9;i++)z>>q[i];assert(ID.count(q));old.push_back(ID[q]);}assert(old.size()==m);fixc.assign(A.size(),0);auto rnd=mt19937(atoi(av[7]));vector<int>mask;for(int h=0;h<(1<<m);h++)if(__builtin_popcount((unsigned)h)==L)mask.push_back(h);shuffle(mask.begin(),mask.end(),rnd);
 for(int h:mask){nodes=0;sub++;fill(fixc.begin(),fixc.end(),0);int d[128]{};vector<int>f;for(int j=0;j<m;j++)if(!(h>>j&1)){int i=old[j];f.push_back(i);fixc[i]++;B s=A[i].b;for(int p=1;p<128;p++)d[p]+=((p<64?s.l:s.h)>>(p%64))&1;}
 array<B,10>t{};bool ok=true;for(int p=1;p<128;p++){int e=k-d[p];if(e>L){ok=false;break;}for(int z=0;z<e;z++)(p<64?t[z].l:t[z].h)|=U(1)<<(p%64);}if(!ok)continue;stackx.clear();if(solve(t,L,0,0)){for(int i:gsol)f.push_back(i);assert(eqcover(f));cerr<<"found "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subset "<<sub<<"\n";ofstream o(av[6]);o<<0<<"\n";for(int i:f){o<<A[i].d;for(int x:A[i].a)o<<" "<<x;o<<"\n";}return 0;}}
 cerr<<"no "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subsets "<<sub<<"\n";}

~~~~~~


<a id="item-0373edcc7482"></a>

### astra_max_plane/seven_small_repair_full.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct B{U l,h;int card()const{return __builtin_popcountll(l)+__builtin_popcountll(h);}bool operator==(B x)const{return l==x.l&&h==x.h;}};B operator|(B x,B y){return{x.l|y.l,x.h|y.h};} B operator&(B x,B y){return{x.l&y.l,x.h&y.h};}B operator-(B x,B y){return{x.l&~y.l,x.h&~y.h};}
struct H{B b;int d,a[8];};vector<H>A;int k,m,L;vector<int>fixc,old,removed,stackx,gsol;vector<int>hit[128];vector<char>cut;map<vector<int>,int>ID;long long nodes=0,sub=0;int lim=300000;vector<int>fc;
bool eqcover(const vector<int>&C){for(int p=1;p<128;p++){int z=0;for(int i:C)if(((p<64?A[i].b.l:A[i].b.h)>>(p%64))&1)z++;if(z<k)return false;}return true;}
// If the final required native points are consistent, recover an exact rational plane.
bool last_plane(B B0,H&ans){
 int E[7][8]{},rank=0,pm=0;static int inv[127];if(!inv[1]){for(int j=1;j<127;j++)for(int k=1;k<127;k++)if(j*k%127==1){inv[j]=k;break;}}
 U h[2]{B0.l,B0.h};for(int b=0;b<2;b++)while(h[b]){int u=__builtin_ctzll(h[b])+64*b;h[b]&=h[b]-1;int v[8];for(int j=0;j<7;j++)v[j]=(u>>j)&1;v[7]=1;bool ins=false;for(int j=0;j<7;j++){if(!v[j])continue;if(pm>>j&1){int q=127-v[j];for(int k=j;k<8;k++)v[k]=(v[k]+q*E[j][k])%127;}else{int q=inv[v[j]];for(int k=j;k<8;k++)E[j][k]=v[k]*q%127;ins=true;pm|=1<<j;rank++;break;}}if(!ins&&v[7])return false;}
 int x[8]{};for(int j=6;j>=0;j--)if(pm>>j&1){int z=E[j][7];for(int i=j+1;i<7;i++)z-=E[j][i]*x[i];x[j]=(z%127+127)%127;}
 // Free variables fixed at zero = adjoin coordinate unit rows with right side 0.
 for(int d=1;d<=32;d++){H o{};o.d=d;int sum=0;for(int j=0;j<7;j++){int q=x[j]*d%127;if(q>63)q-=127;o.a[j]=q;sum+=q;}o.a[7]=2*d-sum;bool ok=true;for(int b=0;b<2;b++){U w=b?B0.h:B0.l;while(w){int u=__builtin_ctzll(w)+64*b;w&=w-1;int y=0;for(int j=0;j<7;j++)if(u>>j&1)y+=o.a[j];if(y!=d){ok=false;break;}}}if(ok){for(int u=1;u<128;u++){int y=0;for(int j=0;j<7;j++)if(u>>j&1)y+=o.a[j];if(y==d)(u<64?o.b.l:o.b.h)|=U(1)<<(u%64);}ans=o;return true;}}
 return false;
}
bool solve(const array<B,10>&T,int r,int hi,int sz){if(++nodes>lim)return false;if(!r)return !T[0].card();B all=T[r-1];if(r==1){H Z;if(!last_plane(all,Z))return false;int id=A.size();A.push_back(Z);stackx.push_back(id);gsol=stackx;return true;}const vector<int>*cand=&fc;int idx=-1;for(int j=0;j<128;j++)if(((j<64?all.l:all.h)>>(j%64))&1){if(idx<0||hit[j].size()<hit[idx].size())idx=j;}if(idx>=0)cand=&hit[idx];
 for(int i:*cand){if(i<hi)continue;if(cut[i]&&fixc[i])continue;B b=A[i].b;if((all-b).card())continue;array<B,10>t{};if(r>1){for(int j=0;j<r-1;j++)t[j]=T[j+1]|(T[j]-b);}stackx.push_back(i);fixc[i]++;if(r==1||solve(t,r-1,i,sz+1)){gsol=stackx;return true;}fixc[i]--;stackx.pop_back();if(nodes>lim)return false;}
 return false;}
int main(int ac,char**av){k=atoi(av[1]);m=atoi(av[2]);L=atoi(av[3]);lim=atoi(av[4]);ifstream z(av[5]);int dd;z>>dd;H s;while(cin>>s.b.l>>s.b.h>>s.d){vector<int>key{s.d};for(int&i:s.a){cin>>i;key.push_back(i);}int i=A.size();ID[key]=i;fc.push_back(i);A.push_back(s);cut.push_back(s.b.card()==64);for(int p=1;p<128;p++)if(((p<64?s.b.l:s.b.h)>>(p%64))&1)hit[p].push_back(i);}
 vector<int>q(9);while(z>>q[0]){for(int i=1;i<9;i++)z>>q[i];assert(ID.count(q));old.push_back(ID[q]);}assert(old.size()==m);fixc.assign(A.size(),0);auto rnd=mt19937(atoi(av[7]));vector<int>mask;for(int h=0;h<(1<<m);h++)if(__builtin_popcount((unsigned)h)==L)mask.push_back(h);shuffle(mask.begin(),mask.end(),rnd);
 for(int h:mask){nodes=0;sub++;fill(fixc.begin(),fixc.end(),0);int d[128]{};vector<int>f;for(int j=0;j<m;j++)if(!(h>>j&1)){int i=old[j];f.push_back(i);fixc[i]++;B s=A[i].b;for(int p=1;p<128;p++)d[p]+=((p<64?s.l:s.h)>>(p%64))&1;}
 array<B,10>t{};bool ok=true;for(int p=1;p<128;p++){int e=k-d[p];if(e>L){ok=false;break;}for(int z=0;z<e;z++)(p<64?t[z].l:t[z].h)|=U(1)<<(p%64);}if(!ok)continue;stackx.clear();if(solve(t,L,0,0)){for(int i:gsol)f.push_back(i);assert(eqcover(f));cerr<<"found "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subset "<<sub<<"\n";ofstream o(av[6]);o<<0<<"\n";for(int i:f){o<<A[i].d;for(int x:A[i].a)o<<" "<<x;o<<"\n";}return 0;}}
 cerr<<"no "<<k<<" "<<m<<" changes "<<L<<" parent "<<av[5]<<" subsets "<<sub<<"\n";}

~~~~~~


<a id="item-c15d06597874"></a>

### astra_max_plane/seven_small_search.py

~~~~~~py
"""Constructive Cauchy-free symmetry-assisted search. Accept only an expanded 127-point native COVER; no infeasibility inferences."""
from seven_round_search_many import group
from functools import lru_cache
from pathlib import Path
from itertools import permutations
from collections import Counter
import numpy as np,json,sys,warnings,random
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent
def getreps(hmin):
 f=(R/'seven_augmented_orbits.tsv').open();next(f)
 for l in f:
  den,s,size,w=l.rstrip().split('\t');a=tuple(map(int,s.split()));ts=Counter({0:1})
  for v in a:ts+=Counter({x+v:c for x,c in ts.items()})
  if ts[int(den)]//2>=hmin:yield int(den),a
def per(a):
 A=Counter(a);keys=tuple(A);v=[]
 def run():
  if len(v)==len(a):yield tuple(v);return
  for i in keys:
   if A[i]:
    A[i]-=1;v.append(i);yield from run();v.pop();A[i]+=1
 yield from run()
def main(g,k,m,hmin,time):
 G=group(g);points=set(range(1,128));ps=[]
 while points:
  s=min(points);ps.append(s);O={min(v:=sum(1<<p[i]for i in range(8)if s>>i&1),255^v)for p in G};points-=O
 patt=np.array([[(s>>i)&1 for i in range(8)]for s in ps],dtype='int16')
 A=[];O=[];L=[]
 for den,a in getreps(hmin):
  choices=set(per(a))
  while choices:
   x=min(choices);orb=sorted({tuple(x[i]for i in p)for p in G});choices-=set(orb)
   if len(orb)>m:continue
   Z=(patt@np.array(orb,dtype=np.int16).T==den).sum(axis=1);A.append(Z);O.append((den,orb));L.append(len(orb))
 A=np.vstack([np.array(A).T,L]);print('start',g,k,m,hmin,len(G),len(ps),len(L),flush=True)
 y=np.array([k]*len(ps)+[m]);up=np.array([float('inf')]*len(ps)+[m]);hi=np.array([m//v for v in L]); # repeated cuts cannot occur if m−1=f6(k)
 if k in [5,6,7,8,9,10,11,12,13,14,15]:
  f6={5:14,6:16,7:18,8:21,9:23,10:26,11:28,12:30,13:33,14:35,15:38}[k]
  for i,(d,o)in enumerate(O):
   if o[0].count(1)==2 and o[0].count(0)==6 and d==1:hi[i]=min(hi[i],m-f6)
 opt=milp(np.zeros(len(L)),integrality=np.ones(len(L)),bounds=Bounds(0,hi),constraints=LinearConstraint(A,y,up),options={'time_limit':time,'threads':1,'mip_rel_gap':1,'presolve':True,'random_seed':k+m})
 print('result',g,opt.status,opt.x is not None,flush=True)
 if opt.x is None:return
 x=np.rint(opt.x).astype('int64');assert np.all(A@x>=y)and (A@x)[-1]==m and min(x)>=0;C=[dict(den=d,normal=v[:7],mult=int(t))for (d,o),t in zip(O,x)if t for v in o]
 Z=[sum(z['mult'] for z in C if sum(c for i,c in enumerate(z['normal'])if s>>i&1)==z['den'])for s in range(128)];assert min(Z[1:])>=k and Z[0]==0 and sum(z['mult']for z in C)==m
 J=dict(n=7,k=k,m=m,group=g,planes=C);(R/'certificate_examples'/('small7_k%d_m%d.json'%(k,m))).write_text(json.dumps(J,separators=(',',':'))+'\n');print('YES',g,k,m,sorted(Counter(Z[1:]).items()),flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))

~~~~~~


<a id="item-575744370d89"></a>

### astra_max_plane/seven_spectra.py

~~~~~~py
"""Native intersection spectra S8 orbits for linear capacity/layer arithmetic."""
from pathlib import Path
from collections import Counter
import sys
R=Path(__file__).parent
def collect():
 fp=R/'seven_layer_spectra.tsv'
 D={};f=(R/'seven_augmented_orbits.tsv').open();next(f)
 for l in f:
  den,s,z,w=l.rstrip().split('\t');a=tuple(map(int,s.split()));w=int(w);d=int(den)
  cnt=Counter({(0,0):1})
  for v in a:
   cnt+=Counter({(t+1,y+v):h for (t,y),h in cnt.items()if t<4})
  sig=tuple(cnt[t,d]//(2 if t==4 else 1)for t in range(1,5));D.setdefault(sig,(d,a,w))
 fp.write_text(''.join(' '.join(map(str,(*sig,d,*s,w)))+'\n'for sig,(d,s,w)in sorted(D.items(),reverse=True)));print(len(D))
if __name__=='__main__':collect()

~~~~~~


<a id="item-3e8ae18fa5c0"></a>

### astra_max_plane/seven_split_lift.py

~~~~~~py
"""Search genuine 7D covers via splitting one augmented 6D coordinate; verify native output. No lower bound from failure."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import numpy as np,json,warnings,sys,os
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
P=Path(__file__).parent;D=P.parent/'astra_cube6'/'small'
def load(p):
 J=json.loads(p.read_text()); C=Counter()
 if 'hyperplanes'in J:
  for r in J['hyperplanes']:
   assert r['b']==1
   v=tuple(r['a']);C[v+(2-sum(v),)]+=1
 else:C={tuple(1-int(x)for x in a):q for a,q in J.items()}
 assert all(sum(v)==2 for v in C);return C
def run(C,i,k,extra,sec):
 A=[];W=[];idx=[]
 for j,(a,m)in enumerate(C.items()):
  assert a[i] in a;x=a[:i]+a[i+1:];z=np.array([sum(v for l,v in enumerate(x)if s>>l&1)for s in range(64)],dtype=int)
  for b in sorted(set(1-z)):
   A.append((z+b==1).astype(int));W.append(x+(int(b),int(a[i]-b)));idx.append(j)
 G=np.vstack([np.array(idx)==j for j in range(len(C))]).astype(int);T=np.concatenate([np.array(A).T,G]);d=list(C.values())
 lo=[k-extra]*64+d;hi=[np.inf]*64+d;U=[d[j]for j in idx]
 r=milp(np.zeros(len(U)),integrality=np.ones(len(U)),bounds=Bounds(0,U),constraints=LinearConstraint(T,lo,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.))
 if r.x is None:return None
 u=np.rint(r.x).astype(int);Y=Counter({w:int(c)for w,c in zip(W,u)if c});Y[(0,)*6+(1,1)]+=extra
 h=[sum(t for a,t in Y.items()if sum(v for j,v in enumerate(a[:7])if s>>j&1)==1)for s in range(128)];assert h[0]==0 and min(h[1:])>=k and sum(Y.values())==sum(d)+extra
 return Y,Counter(h[1:])
def main(k,m,sec):
 for p in sorted(D.glob('upper-%d-*.json'%k),key=lambda p:int(p.name.split('-')[2])):
  C=load(p);z=sum(C.values());extra=m-z
  if extra<0:continue
  for i in range(7):
   r=run(C,i,k,extra,sec)
   if r:
    Y,h=r;out=dict(n=7,k=k,m=m,source=p.name,split=i,extra=extra,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v])
    path=P/'certificate_examples'/('small7_k%d_m%d_split.json'%(k,m));path.write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',k,m,p,i,extra,sorted(h.items()),flush=True);return
  print('no',k,m,p.name,extra,flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-feb944ccfef6"></a>

### astra_max_plane/seven_split_templates.py

~~~~~~py
"""Lift incident-six-plane representatives; constructive only."""
from seven_split_lift import run,P
from collections import Counter
from pathlib import Path
import sys,json
pa=P.parent/'astra_cube6/robust11/three_patterns/small_pair_table/lift7_support/six6_16_inequiv.json';J=json.loads(pa.read_text())
a,b=map(int,sys.argv[1:3])
for j in range(a,len(J),b):
 C=Counter()
 for d,x in J[j]:assert d==1 and sum(x)==2;C[tuple(x)]+=1
 for i in range(7):
  r=run(C,i,6,1,4)
  if r:
   Y,h=r;N=dict(n=7,k=6,m=17,base=j,split=i,planes=[dict(den=1,normal=a[:7],mult=v)for a,v in Y.items()if v]);(P/'certificate_examples'/'small7_k6_m17_lift.json').write_text(json.dumps(N,separators=(',',':'))+'\n');print('YES',j,i,sorted(h.items()),flush=True);sys.exit()
 print('none',j,flush=True)

~~~~~~


<a id="item-e33c62ae0014"></a>

### astra_max_plane/seven_subperiod.py

~~~~~~py
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
import json,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from star_cover_witness import solve_mod
import sys,warnings
warnings.filterwarnings("ignore",message="Unrecognized options")
def go(q,t=90):
 root=Path(__file__).parent/'certificate_examples';J=json.loads((root/'tight_cyclic_7_393_g0.json').read_text());cs=[z['normal']for z in J['planes']];lim=np.array([z['mult']for z in J['planes']]);X=np.array([[s>>i&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(cs).T==1).astype('int64');y=np.array([q]*127);g=None
 for p in [2,3,5,7,11,13,17,19,23]:
  try:x=solve_mod(A%p,y%p,p,p)
  except AssertionError:print('EXCLUDED fixed support mod',p,flush=True);return
 print('PASSED rational small-prime necessities',q,len(cs),flush=True)
 r=milp(np.zeros(len(cs)),integrality=np.ones(len(cs)),bounds=Bounds(0,lim),constraints=LinearConstraint(A,y,y),options={'time_limit':t,'threads':1,'mip_rel_gap':1})
 print(q,r.status,r.x is not None,flush=True)
 if r.x is None:return
 x=np.rint(r.x).astype('int64');assert np.array_equal(A@x,y)and np.all(x<=lim)and min(x)>=0
 w=lim-x;k=393-q;E=15;out=[dict(normal=c,mult=int(a))for c,a in zip(cs,w)if a]
 yy=A@w;assert all(c==k+int(s==E)for s,c in enumerate(yy,1))
 (root/('seven_singledefect_%d.json'%k)).write_text(json.dumps(dict(k=k,m=int(sum(w)),planes=out),separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-8ccd216ca962"></a>

### astra_max_plane/seven_symmetric_example.py

~~~~~~py
"""Small symmetric orbit witnesses; the separate verifier uses only native point-plane incidence."""
import sys,json,itertools,math
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
def parts(k,m=999):
 if not k:yield ();return
 for j in range(1,min(k,m)+1):
  for z in parts(k-j,j):yield(j,)+z
def build():
  O=[]
  for b in parts(6):
   b=tuple(b)+(0,)*(8-len(b));vs=set(itertools.permutations(tuple(1-i for i in b)))
   h=[sum(sum(a[:t])==1 for a in vs)for t in range(1,5)]
   O.append((b,len(vs),h))
  return O
def go(k):
 o=build();D=[7,12,15,16];r=k%16 if k%16<=4 else 0
 y=np.array([((k+v-1)//v)*v for v in D[:3]]+[((k-r+15)//16)*16]);A=np.array([x[-1]for x in o]).T
 z=milp(np.array([1.]*len(o)),integrality=np.ones(len(o)),bounds=Bounds(0,np.inf),constraints=LinearConstraint(A,y,y))
 print(k,z.message,flush=True)
 if z.x is None:return
 x=np.rint(z.x).astype('int64');assert np.array_equal(A@x,y)
 R=Path(__file__).parent/'certificate_examples';m=sum(v*s for v,(_,s,h)in zip(x,o))+r
 out=dict(n=7,k=k,m=int(m),central_const=r,orbits=[dict(deficit=list(b),mult=int(v))for v,(b,s,h)in zip(x,o)if v])
 (R/('seven_sym_k%d.json'%k)).write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__': 
 for k in map(int,sys.argv[1:]):go(k)

~~~~~~


<a id="item-c5fd6a091e78"></a>

### astra_max_plane/seven_targeted.py

~~~~~~py
from seven_round_search_many import go
from pathlib import Path
import sys,random
n=sys.argv[1];tm=int(sys.argv[2]);atoms=sys.argv[3:]
for token in atoms:
 j,k=map(int,token.split(':'));go(n,j,j,k,tm,k,3)

~~~~~~


<a id="item-c6fb7cea0b96"></a>

### astra_max_plane/seven_triangle_aggregate.py

~~~~~~py
"""Three-color lifting: aggregate over unordered levels first, then assign individual triangular labels.
Only real, natively checked positive witnesses are claimed."""
import os,sys;from seven_triangle_construct import native,B0,P,milp,Bounds,LinearConstraint,np,json,itertools,Counter,random
from functools import cache
@cache
def choices(h):
 d,a,V=native[h];v=np.array(V);levels=set(V);L=sum(a[:5]);M=3*d-a[5];assert M==d+L;R={tuple(sorted((x,y,M-x-y)))for x in levels for y in levels};R=sorted(R);return R,np.array([[t.count(x)for x in V]for t in R],dtype=int)
def go(idx,H,secs,tries):
 m=14;C=[];J=[];T=[];r=np.random.default_rng(3123+idx);A=[]
 for j,h in enumerate(H):
  Cj,M=choices(h)
  for c,row in zip(Cj,M):C.append(c);J.append(j);T.append(h);A.append(row)
 A=np.vstack([np.array(A).T,np.array([np.array(J)==j for j in range(m)])]).astype(int);Y=np.array([12]*32+[1]*m);E=np.array([np.inf]*32+[1]*m);B=Bounds(0,np.ones(A.shape[1]));L=LinearConstraint(A,Y,E)
 for att in range(tries):
  co=r.random(A.shape[1])*.3-r.random()*np.array([max(0,min(24,int(x.sum())))/24 for x in A[:32].T]);z=milp(co,integrality=np.ones(A.shape[1]),bounds=B,constraints=L,options=dict(time_limit=secs,threads=1,mip_rel_gap=1.,random_seed=144*idx+att));
  if z.x is None:continue
  y=np.rint(z.x).astype(int);assert np.all(A@y>=Y)and sum(y)==14;active=np.flatnonzero(y);cores=[C[j]for j in active];F=[];G=[];O=[]
  for j,(h,t)in enumerate(zip(H,cores)):
   p=sorted(set(itertools.permutations(t)));p=p[:1]if j==0 or (all(len(set(u))==1 for u in cores[:j]))else p;V=np.array(native[h][2]);
   for w in p:F.append(np.concatenate([V==a for a in w]));G.append(j);O.append(w)
  TT=np.vstack([np.array(F).T,np.array([np.array(G)==j for j in range(m)])]).astype(int);yy=[4]*96+[1]*m;uu=[np.inf]*96+[1]*m;zz=milp(np.zeros(len(G)),integrality=np.ones(len(G)),bounds=Bounds(0,1),constraints=LinearConstraint(TT,yy,uu),options=dict(time_limit=2,threads=1,mip_rel_gap=1.))
  if zz.x is None:print('uncolored',idx,att,flush=True);continue
  sel=np.flatnonzero(np.rint(zz.x).astype(int));L0=[]
  for i in sel:
   j=G[i];d,a,_=native[H[j]];s,t,u=O[i];assert s+t+u==3*d-a[5];L0.append(dict(den=d,normal=a[:5]+(d-s,d-t),mult=1))
  for t in [(1,0),(0,1),(1,1)]:L0.append(dict(den=1,normal=(0,)*5+t,mult=1))
  hist=[sum(sum(c for j,c in enumerate(b['normal'])if s>>j&1)==b['den']for b in L0)for s in range(128)];assert hist[0]==0 and min(hist[1:])>=6 and len(L0)==17
  o=dict(n=7,k=6,m=17,source='triangle-three-colors',base=idx,planes=L0);(P/'certificate_examples'/'small7_k6_m17_triangle.json').write_text(json.dumps(o,separators=(',',':'))+'\n');print('YES',idx,att,Counter(hist[1:]),flush=True);return 1
 return 0
if __name__=='__main__':
 L=[list(map(int,l.split()))for l in (B0/'all144k6.txt').read_text().splitlines()];C=list(range(len(L)));random.Random(123).shuffle(C);a,b,s,t=map(int,sys.argv[1:]);
 for i in C[a::b]:
  if go(i,L[i],s,t):break
  print('next',i,flush=True)

~~~~~~


<a id="item-47471ab3f5f5"></a>

### astra_max_plane/seven_triangle_construct.py

~~~~~~py
"""Positive 17/6 search from genuine 5D 14/6 templates, with a triangle on the three split labels.
Fixing actual 5D restrictions is NOT a proof of impossibility if search fails."""
import itertools,json,sys,os,random,warnings,numpy as np
from collections import Counter
from pathlib import Path
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore');P=Path(__file__).parent;B0=P.parent/'astra_cube6'/'small';native={}
for l in (P.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
 d,*x,sz=map(int,l.split())
 for a in set(itertools.permutations(x)):
  V=[0]
  for c in a[:5]:V+=[z+c for z in V]
  h=sum(1<<(s-1)for s in range(1,32)if V[s]==d);native[h]=(d,a,V)
def run(I,H,sec,rel):
 cand=[];ind=[];coef=[];m=len(H)
 for j,h in enumerate(H):
  d,a,V=native[h];vals=set(V);S=set();v=np.array(V)
  for t,u in itertools.product(vals,repeat=2):S.add((t,u));S.add((t,u-t+d));S.add((u-t+d,t))
  for t,u in S:
   w=np.concatenate([v==t,v==u,v==(t+u-d)]);cand.append(w);ind.append(j);coef.append((d,a,(d-t,d-u)))
 A=np.vstack([np.array(cand).T,np.array([np.array(ind)==j for j in range(m)])]).astype(int);nb=len(cand);low=np.array([4]*96+[1]*m);hi=np.array([np.inf]*96+[1]*m)
 # All three upper sheets equivalent; require one nondecreasing? not for individual slots simultaneously.
 z=linprog(np.zeros(nb),A_ub=-A[:96],b_ub=-low[:96],A_eq=A[96:],b_eq=low[96:],bounds=(0,1),options=dict(threads=1));
 if z.x is None:return 'LP'
 if rel:return 'LPOK'
 r=milp(np.zeros(nb),integrality=np.ones(nb),bounds=Bounds(0,np.ones(nb)),constraints=LinearConstraint(A,low,hi),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.,random_seed=72+I))
 if r.x is None:return str(r.status)
 y=np.rint(r.x).astype(int);assert np.all(A@y>=low)and np.all((A@y)[96:]==1);L=[]
 for i in np.flatnonzero(y):
  d,a,(s,t)=coef[i];v=tuple(a[:5])+(s,t);L.append(dict(den=d,normal=v,mult=1))
 for v in [(1,0),(0,1),(1,1)]:L.append(dict(den=1,normal=(0,)*5+v,mult=1))
 h=[sum(sum(c for j,c in enumerate(b['normal'])if s>>j&1)==b['den']for b in L)for s in range(128)];assert h[0]==0 and min(h[1:])>=6
 out=dict(n=7,k=6,m=17,source='five-six triangle',base=I,planes=L);(P/'certificate_examples'/'small7_k6_m17_triangle.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',I,Counter(h[1:]),flush=True);return 'YES'
if __name__=='__main__':
 L=[list(map(int,l.split()))for l in (B0/'all144k6.txt').read_text().splitlines()];inds=list(range(len(L)));random.Random(353).shuffle(inds);j,step,secs,rel=map(int,sys.argv[1:]);
 for i in inds[j::step]:
  s=run(i,L[i],secs,rel);print(i,s,flush=True)
  if s=='YES':break

~~~~~~


<a id="item-c9d97c6db1f3"></a>

### astra_max_plane/seven_variable_dual.py

~~~~~~py
"""Proof ledger: bound each individual column multiplicity with integer row prices and an exact sorted-slot maximization. Verify mode uses only integer arithmetic, no numerical optimizer."""
from pathlib import Path
import sys,json,gzip
import numpy as np
def inp(f):
 with open(f)as F:
  t,r,n=map(int,F.readline().split());L=np.fromstring(F.readline(),int,sep=' ');H=np.fromstring(F.readline(),int,sep=' ');ls=[s.split()for s in F]
 M=np.array([[int(i)for i in l[2]]for l in ls]).T;U=np.array([int(l[0])for l in ls]);assert M.shape==(r,n) and len(H)==len(L)==r
 return t,M,U,L,H
def init(A,U,L,H,t):
 H=np.minimum(t,H);L=np.maximum(0,L);U=np.minimum(U,np.where(A!=0,H[:,None],t-L[:,None]).min(axis=0));up=np.flatnonzero(H<t);dn=np.flatnonzero(L>0);B=np.vstack([A[up],-A[dn]]);b=np.r_[H[up],-L[dn]]
 return B,b,U,H,L
def close(A,V,H,L,t):
 return min(V)<0 or sum(V)<t or (A@V<L).any()or(sum(V)-A@V<t-H).any()
def gen(f,fn):
 from scipy.optimize import linprog
 import warnings
 warnings.filterwarnings('ignore');t,A,U,L,H=inp(f);B,b,U,H,L=init(A,U,L,H,t);n=len(U);out=[];V=U.copy();C=np.eye(n);J=np.ones((1,n));F=B.astype(float);E=np.c_[np.zeros(n),U]
 for i,c in enumerate(C):
  q=linprog(-c,A_ub=F,b_ub=b,A_eq=J,b_eq=[t],bounds=E,options=dict(threads=1));assert q.success
  if -q.fun>=U[i]-1e-7:continue
  for scale in [10000,1000000,100000000]:
   h=np.asarray(np.rint(np.maximum(0,-q.ineqlin.marginals)*scale),dtype=np.int64);assert int(h.max(initial=0))*max(len(B),1)*max(t+1,1)<2**61
   v=-h@B;v[i]+=scale;upper=(h@b+sum(sorted((int(w) for w,u in zip(v,U)for _ in range(u)),reverse=True)[:t]))//scale
   if upper<U[i]:
    V[i]=upper;out.append([i,int(upper),scale,[[int(j),int(h[j])]for j in np.flatnonzero(h)]])
    break
  if close(A,V,H,L,t):break
 assert close(A,V,H,L,t),('open',len(V),sum(V>0));openfile=gzip.open if str(fn).endswith('.gz')else open
 with openfile(fn,'wt')as g:json.dump(out,g,separators=(',',':'));g.write('\n')
 return len(out)
def verify(f,fn):
 t,A,U,L,H=inp(f);B,b,U,H,L=init(A,U,L,H,t);openfile=gzip.open if str(fn).endswith('.gz')else open
 with openfile(fn,'rt')as g:rows=json.load(g)
 V=U.copy()
 for i,ub,scale,ys in rows:
  assert scale>0 and 0<=i<len(U) and all(0<=j<len(b)and h>=0 for j,h in ys)
  # Pure Python (unbounded integer) reevaluation with sorted physical slots; no trusting a supplied LP, sign, scale, index or derived bound.
  v=[(scale if k==i else 0)-sum(h*int(B[j,k]) for j,h in ys)for k in range(len(U))];q=sum(h*int(b[j])for j,h in ys)+sum(sorted((z for k,z in enumerate(v)for _ in range(int(U[k]))),reverse=True)[:t]);assert q//scale<=ub
  V[i]=min(V[i],ub)
 assert close(A,V,H,L,t);print(Path(f).name,len(U),len(rows),sum(V>0),int(sum(V)), 'integer verified NO',flush=True)
if __name__=='__main__':
 f,fn=sys.argv[2:];mode=sys.argv[1]
 if mode=='make':gen(f,fn)
 verify(f,fn)

~~~~~~


<a id="item-7edce0359df3"></a>

### astra_max_plane/six18_c7_shadow_fold.py

~~~~~~py
"""6D18/7 with marked full genuine C7 exactly, whose chosen contraction has precisely seven local true cuts. C6 inherited; by five-dimensional sharp chord theorem extra cut must be a diameter. Enumerate every lift of the one remaining folded diameter; ten original noncuts drawn from a shadow-preserving native library. Search/certificates for each branch."""
from six18_shadow_layers import build,P
from itertools import combinations
from pathlib import Path
from collections import Counter
import json,numpy as np,sys,time,os
from scipy.optimize import linprog
def go(folder,passes):
 folder=Path(folder);folder.mkdir(exist_ok=True,parents=True);raw,B,H=build();nat=np.array([[s>>i&1 for i in range(7)]for s in range(64)],dtype=np.int16);cy=[(i,(i+1)%7)for i in range(7)];G=np.array([(nat[:,i]^nat[:,j])for i,j in cy]);# on x5=0 (x6=0), i.e. parent ordinary integer index modulo32.
 E=list(combinations(range(6),2));cuts5=np.array([(nat[:32,i]^nat[:32,j])for i,j in E]);B=B[:,1:];rr=np.maximum(0,7-G.sum(axis=0))[1:];c,d=0,0
 for edge in ((0,3),(1,4),(2,5)):
  hit=cuts5[E.index(edge)];active=[q for q in edge if q<5];s=nat[:32,active].sum(axis=1);wl=[None]+([]if 5 in edge else [0,2])
  for b in wl:
   # noncut source constraint excludes critical 16-point outer cuts. For nonincident, levels0,2 are allowed. Generic empty extension always included but dominated by any nonempty lift of this same local row. Reflection swaps 0,2 when both endpoints not marked.
   if b is None and 5 not in edge:continue
   off=np.zeros(32,dtype=int)if b is None else (s==b);h=np.r_[hit,off][1:];R=np.maximum(0,rr-h);U=np.arange(len(raw));prices=[];rng=np.random.default_rng(725+sum(edge));tg=f'{edge[0]}{edge[1]}_{b}';start=time.monotonic()
   for it in range(passes):
    dr=R.astype(float)+rng.normal(0,[0,.15,.45,1][it%4],63);dr=np.maximum(dr,0);V=B[U];I=np.arange(len(U))if len(U)<6500 else rng.choice(len(U),350,replace=False)
    for tx in range(80):
     z=linprog(-dr,A_ub=V[I],b_ub=np.ones(len(I)),bounds=(0,1),method='highs',options={'threads':1});assert z.success;y=np.rint(z.x*1000000).astype(int);sc=V@y;ma=max(sc)
     if len(I)==len(U)or ma<=1000010:break
     top=min(56,len(U)-1);hi=np.argpartition(-sc,top)[:top];I=np.union1d(I,hi)
    sc=V@y;mx=int(sc.max());d0=int(R@y);prices.append(y.tolist())
    if d0>10*mx:U=U[:0];break
    U=U[sc>=d0-9*mx]
   print('branch',tg,'kept',len(U),'prices',len(prices),'seconds',round(time.monotonic()-start,1),flush=True);np.savez_compressed(folder/f'b{tg}.npz',raw=raw[U],req=R,ex=h,weights=np.asarray(prices),edge=edge,off=-1 if b is None else b)
if __name__=='__main__':go(sys.argv[1],int(sys.argv[2]))

~~~~~~


<a id="item-137960a37bde"></a>

### astra_max_plane/six18_c7_shadow_typed.py

~~~~~~py
"""Lift precise seven-cut C6+diameter shadows at all 249 unexpanded shadow layer profiles and original 63 vertices; any yes is a realizable 6D18 system (provided the output rows decoded). All negatives use checked integer trees."""
from pathlib import Path
from itertools import combinations
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
import sys,time,json,numpy as np
from collections import Counter
def make(src,prof):
 z=np.load(src);raw=z['raw'];d=z['req'].tolist();cut0=z['ex'];row=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little');lev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);Q=np.array([lev==s for s in (1,2,3)]);sigs=row[:,1:32]@Q.T;U,pr=json.load(open(prof));ex=np.array(z['edge']);cy=sorted(tuple(sorted((i,(i+1)%7)))for i in range(7));X=np.array([[s>>i&1 for i in range(7)]for s in range(64)]);feat=[row[:,1:]];d0=[]
 for i,j in cy:
  blk=[{i,j}]+[{a}for a in range(7)if a not in(i,j)];ind={a:q for q,t in enumerate(blk)for a in t};F=list(combinations(range(6),2));G={tuple(sorted((ind[a],ind[b])))for a,b in cy if (a,b)!=(i,j)};g={i:{j for j in range(6)if tuple(sorted((i,j)))in G}for i in range(6)};ch={v for v in F if v not in G};dia={v for v in ch if not g[v[0]]&g[v[1]]};f=(X[:,i]==X[:,j]);fixed=np.array([((X[:,min(blk[a])]^X[:,min(blk[b])])&f)for a,b in F]);bits0=np.packbits(fixed.astype('uint8'),axis=1,bitorder='little').copy().view('<u8').reshape(-1);fold=int(np.packbits(f.astype('uint8'),bitorder='little').view('<u8')[0]);rr=np.r_[raw,np.uint64(sum(1<<(k+1)for k,e in enumerate(cut0)if e))];si=np.array([q in ch for q in F]);di=np.array([q in dia for q in F]);top=(rr[:,None]&np.uint64(fold))==bits0;ww=np.stack([top[:,si].any(axis=1),top.sum(axis=1)+top[:,di].any(axis=1)],axis=1).astype(np.int16);feat.append(ww[:-1]);d0+=([1,2]-ww[-1]).tolist()
 F=np.c_[*feat];D=d+d0;ix={tuple(v):j for j,v in enumerate(U)};G=np.array([ix[tuple(q)]for q in sigs]);opt={str(j):F[G==j].astype(int).tolist()for j in range(len(U))};return {'target':D,'options':opt,'profiles':pr,'layers':(lev-1).tolist()},G,raw
if __name__=='__main__':
 src,pro,dr=sys.argv[1:4];sec=float(sys.argv[4]);dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);J,G,R=make(src,pro);rr=Counter()
 for k in range(len(J['profiles'])):
  f=dr/f'case{k:04d}.json'
  if f.exists()and json.load(open(f))['st']in ('yes','NO'):continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));rr[z['st']]+=1
  if z['st']=='yes':
   a=np.concatenate([np.flatnonzero(G==i)for i,n in J['profiles'][k][1]]);p=[str(R[a[j]])for j,c in z['wit']for _ in range(c)];assert len(p)==10;print('NATIVE MASK YES',k,p,flush=True);(dr/'witness.json').write_text(json.dumps(p));break
  if k%40==0:print(k,dict(rr),flush=True)
 print('RESULT',dict(rr),flush=True)

~~~~~~


<a id="item-578c8e66e819"></a>

### astra_max_plane/six18_c7_typed.py

~~~~~~py
"""Can an actual six-dimensional 18-sheet 7-cover have true-cut graph exactly the 7-cycle? Each of its seven edge folds gives a 5D17/7 C6, so must supply a chord. All dimensions and native quotient expenses are recorded; integer orbit relaxations NO are sufficient, YES are never misidentified with a native cover."""
from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
import numpy as np,json,sys,os,time
from six18_cut_bands import C,H,cut
from seven19_orbit_integer import solve
P=Path(__file__).parent;E=list(combinations(range(7),2));cy={tuple(sorted((i,(i+1)%7)))for i in range(7)};N=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)],dtype=np.int16);dem=7-np.array([[(s>>i^s>>j)&1 for i,j in cy]for s in range(1,64)]).sum(axis=1)
def geometry(prof,mark=()):
 aut=[p for p in permutations(range(7))if all(p[j]==j for j in mark)and{tuple(sorted((p[i],p[j])))for i,j in cy}==cy];S=list(sorted(H));P0=json.loads(Path(prof).read_text());ps=[(e,[(S.index(tuple(h)),n)for h,n in v])for e,v in P0];inter=sorted({i for e,x in ps for i,n in x});pt=set(range(1,64));PO=[];T=[];L=[]
 while pt:
  s=min(pt);o=sorted({min(w:=sum(1<<p[i]for i in range(7)if s>>i&1),127^w)for p in aut});pt-=set(o);PO.append(o);T.append(int(sum(dem[s-1]for s in o)));L.append(min(s.bit_count(),7-s.bit_count())-1)
 X=np.array([[s in g for g in PO]for s in range(1,64)],dtype=np.int16);d2p=list(combinations(range(7),2));Fp={};b=[1]
 def rec(i):
  if i==7:
   n=len(b)-1
   if n not in(2,3,4,5):return
   g=sum(1<<j for j,(l,r)in enumerate(E)if any((h>>l&1)and(h>>r&1)for h in b));im=sum(any(h>>i&1 and h>>j&1 for h in b)for i,j in cy);allowed=18-[0,7,11,13,15,17][n]-im;M=sum(1<<(s-1)for s in range(1,64)if all((s&h)in(0,h)for h in b));c,k={2:(1,21),3:(3,50),4:(3,55),5:(3,57)}[n];F0= k-c*(18-im)-(7-im);F0+=int(n==5 and im==1 and bool(os.environ.get("SIX_C7_EIGHT_FOLD")));Fp[g]=(M,n,c,-allowed,F0);return
  for j in range(len(b)):b[j]|=1<<i;rec(i+1);b[j]^=1<<i
  b.append(1<<i);rec(i+1);b.pop()
 rec(1);Fpt=[];rem=set(Fp);trans=[[1<<E.index(tuple(sorted((p[i],p[j]))))for i,j in E]for p in aut];s0=[];dim=[];mul=[];rng=[]
 while rem:
  x=min(rem);ix=[j for j in range(21)if x>>j&1];o=sorted({sum(p[i]for i in ix)for p in trans});rem-=set(o);M,n,c,em,cc=Fp[x];s0.append(len(Fpt));Fpt.extend(Fp[x][0]for x in o);dim.extend([1<<(n-1)]*len(o));mul.append(c);T.extend([len(o)*em,len(o)*cc]);rng.append(len(o))
 Fpt=np.array(Fpt,dtype=np.uint64);mul=np.array(mul);rng=np.array(rng);dim=np.array(dim);O={};abc=[]
 for i,j in cy:
  B=[{i,j}]+[{x}for x in range(7)if x not in(i,j)];idx={x:k for k,q in enumerate(B)for x in q};fx={tuple(sorted((idx[a],idx[b])))for a,b in cy if (a,b)!=(i,j)};lost=[(u,v)for u,v in combinations(range(6),2)if(u,v)not in fx];bm=np.array([[x in q for q in B]for x in range(7)],dtype=np.int16);abc.append((bm,lost))
 T.append(7)
 for w in inter:
  opts=[]
  for i in H[S[w]]:
   d,wt,*a=C[i];zz=set(permutations(a));vv=[]
   while zz:
    v=zz.pop();zz.difference_update(tuple(v[j]for j in p)for p in aut);vv.append(v)
   V=np.array(vv,dtype=np.int16);inc=(N@V.T==d).T;tmp=np.packbits(np.c_[inc,np.zeros(len(V),dtype=np.int8)],axis=1,bitorder='little').copy().view('<u8').reshape(-1);x0=inc.astype(np.int16)@X;Z=np.bitwise_count(tmp[:,None]&Fpt);e=np.add.reduceat(Z==0,s0,axis=1,dtype=np.int16);cu=np.add.reduceat(Z==dim,s0,axis=1,dtype=np.int16);v=np.stack([-e,cu-e*mul],axis=2).reshape(len(V),-1);q=np.zeros(len(V),dtype=np.int16)
   for bm,ll in abc:
    aa=V@bm;ok=np.count_nonzero(aa,axis=1)==2;g=aa==d;v1=np.any(np.stack([g[:,k]&g[:,l]for k,l in ll]),axis=0);q+=ok&v1
   opts.append(np.c_[x0,v,q])
  f=np.unique(np.vstack(opts),axis=0);O[str(w)]=f.tolist()
 # Globally tautological rows only, then root caps against each individual native derived option (all fully labelled alternatives represented).
 d=np.array(T);all0=np.concatenate([np.array(x)for x in O.values()]);keep=np.r_[np.ones(len(PO),dtype=bool),11*all0[:,len(PO):].min(axis=0)<d[len(PO):]];M=11*all0.max(axis=0)-d;hi=all0.max(axis=0);J= {'target':d[keep].tolist(),'layers':L,'profiles':ps,'options':{k:np.asarray(v)[np.all(hi-np.asarray(v)<=M,axis=1)][:,keep].tolist()for k,v in O.items()}};return J
if __name__=='__main__':
 dr=Path(sys.argv[2]);dr.mkdir(exist_ok=True,parents=True);Jf=dr/'geo.json'
 if Jf.exists():J=json.loads(Jf.read_text())
 else:J=geometry(sys.argv[1],tuple(map(int,sys.argv[4]))if len(sys.argv)>4 else());Jf.write_text(json.dumps(J,separators=(',',':')))
 print('geo',len(J['target']),sum(map(len,J['options'].values())),len(J['profiles']),flush=True);st=Counter()
 for k in list(map(int,sys.argv[5].split(',')))if len(sys.argv)>5 else range(len(J['profiles'])):
  f=dr/f'case{k:04d}.json'
  if f.exists()and json.loads(f.read_text())['st']=='NO':continue
  z=solve(J,k,time.monotonic()+float(sys.argv[3]));st[z['st']]+=1;f.write_text(json.dumps(z,separators=(',',':')))
  if k%100==0:print(k,st,flush=True)
 print('run',st,flush=True)

~~~~~~


<a id="item-a2b8f38fa516"></a>

### astra_max_plane/six18_cut_bands.py

~~~~~~py
"""Native six-cube eighteen sevenfold surfaces: all-real cut-number layer profiles and rigorous fourth/sixth Fourier pigeonhole bounds."""
from pathlib import Path
import sys
from itertools import combinations
from collections import Counter,defaultdict
import numpy as np
P=Path(__file__).parent;C=[tuple(map(int,l.split()))for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines()];assert len(C)==243
# In addition to all maximal noncuts use the one primitive wedge class, so the cut number is that of the original rows, not a chosen maximalization.
C.append((2,0,0,0,0,0,1,1,2));E=[(i,j)for i in range(7)for j in range(i+1,7)];mat=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)]);V=[min(s.bit_count(),7-s.bit_count())for s in range(1,64)]
H=defaultdict(list);layer=np.array([np.array(V)==i for i in (1,2,3)]);ys=np.array([5,1,3]);cs=np.array([2,10,20]);need=np.array([49,147,245]);Ms=[np.array([[1-2*((s&f).bit_count()%2)for s in range(1,64)]for f in range(128)if f.bit_count()==w])for w in(4,6)];W=[]
for i,(d,w,*a)in enumerate(C):
 h=mat@a==d;s=tuple(map(int,layer.astype(int)@h));W.append([M@h for M in Ms]);H[s].append(i)
cut=(2,10,20);B=(3,9,12);T=(0,6,18)
def go(p,out):
 t=18-p;D=60*t+int(ys@(p*cs-need));assert D==-47+20*p
 S=sorted([s for s in H if s!=cut and 60-ys@s<=D],key=lambda s:(ys@s,s));A=np.array(S);M=np.maximum.accumulate(A[::-1],axis=0)[::-1];L=60-A@ys;c=[(np.max(np.stack([np.cumsum(np.sort(W[i][0])[::-1]) for i in H[s]]),axis=0),min(W[i][1].min()for i in H[s]),max(W[i][1].max() for i in H[s]),min(W[i][1].max()for i in H[s]),max(W[i][1].min()for i in H[s]))for s in S]
 st=Counter();counts=[];sol=[];bo=S.index(B);to=S.index(T)
 def visit(ex):
  st['layer']+=1;ev=sum(ex);lo=sum(c[i][1]*v for i,v in sol);hi=sum(c[i][2]*v for i,v in sol)
  if any(lo-c[i][1]+c[i][3]>ev-7 or hi-c[i][2]+c[i][4]<-7-ev for i,v in sol):return
  st['six']+=1;co=dict(sol);b=co.get(bo,0)-co.get(to,0)
  if b>0:
   ar=sum((c[i][0]*n for i,n in sol if i not in (bo,to)),start=np.zeros(35,dtype=int));nn=np.arange(1,36); ok=ar>=(24-7-ev)*nn
   if np.max(np.floor_divide(ar[ok]+(7+ev)*nn[ok],24),initial=0)<b:return
  st['four']+=1;counts.append((tuple(map(int,ex)),[(S[i],v)for i,v in sol]))
 def dfs(i,rem,ex,D):
  if np.any(ex+rem*M[i]<0):return
  m=rem if not L[i]else min(rem,D//L[i]);low=rem if i==len(S)-1 else 0
  for n in range(low,m+1):
   z=ex+n*A[i]
   if n:sol.append((i,n))
   if i+1==len(S):
    if min(z)>=0:visit(z)
   else:dfs(i+1,rem-n,z,D-n*L[i])
   if n:sol.pop()
 dfs(0,t,p*cs-need,D);print('p',p,'cost budget',D,'signature types',len(S),'result',st,flush=True)
 import json
 Path(out).write_text(json.dumps(counts,separators=(',',':'))+'\n')
if __name__=='__main__':go(int(sys.argv[1]),sys.argv[2])

~~~~~~


<a id="item-0ed9e238a8bc"></a>

### astra_max_plane/six18_cycle_shadow_replay.py

~~~~~~py
"""Cold proof that a hypothetical actual 6D18/7 with true cut graph exactly C7 has at least 8 true cuts after contracting any of its 7 edges. Complete candidate geometry regenerated, nonnegative 63-point prices checked, 249 profile trees and remaining raw point/Walsh spectra re-evaluated. No LP used. Use a fresh work dir; --pack extracts already-complete generation trees."""
from pathlib import Path
from itertools import combinations
from scipy import sparse  # no optimizer
from six18_shadow_layers import build,profiles,P
from six18_c7_shadow_typed import make
from six18_shadow_mod_input import go
from seven19_orbit_proof import test
import json,gzip,numpy as np,sys,subprocess
C=P/'certificate_examples'/'six18_C7_shadow_prices.json.gz'
def pack(src):
 src=Path(src);Q={}
 for z in ('b03_0','b03_2','b25_None'):
  srcf=src/(z+'.npz');r=np.load(srcf);grp=src/z;L=[json.load(open(grp/f'case{k:04d}.json'))for k in range(249)];Q[z]=[r['weights'].tolist(),[x['tree']if x['st']=='NO'else None for x in L]]
 with gzip.open(C,'wt',compresslevel=9)as f:json.dump(Q,f,separators=(',',':'))
def run(dr):
 dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);assert not any(dr.iterdir()),'use empty workspace';Q0=json.load(gzip.open(C,'rt'));raw,B,H=build();U,pr=profiles(H,7);assert len(pr)==249;pr0=dr/'prof.json';pr0.write_text(json.dumps([[list(map(int,v))for v in U],pr]));exe=dr/'mod';subprocess.run(['c++','-O3','-std=c++17',P/'six18_shadow_mod.cpp','-o',exe],check=True);N=np.array([[s>>i&1 for i in range(7)]for s in range(64)],dtype=np.int16);cy=[(i,(i+1)%7)for i in range(7)];base=np.sum([(N[:,i]^N[:,j])for i,j in cy],axis=0);obs=[]
 for z,ef,k in [('b03_0',(0,3),0),('b03_2',(0,3),2),('b25_None',(2,5),None)]:
  pp,tr=Q0[z];df=dr/z;df.mkdir();b0=N[:32,ef[0]]^N[:32,ef[1]];s=N[:32,[i for i in ef if i<5]].sum(axis=1);off=np.zeros(32,dtype=bool)if k is None else s==k;h=np.r_[b0,off][1:];R=np.maximum(0,7-base[1:]-h);idx=np.arange(len(B))
  for price in pp:
   y=np.array(price,dtype=np.int64);assert y.min()>=0 and sum(map(int,y))*17<2**62;v=B[idx,1:]@y;gap=int(R@y);mx=int(v.max());idx=idx[v>=gap-9*mx]
   if not len(idx):break
  if not len(idx):print(z,'all 226837 upper masks priced out',flush=True);obs.append((0,0,0));continue
  sf=df/'data.npz';np.savez(sf,raw=raw[idx],req=R,ex=h,edge=ef);J,_,_=make(sf,pr0);nn=0;left=[]
  for i,t in enumerate(tr):
   if t is None:left.append(i);(df/f'case{i:04d}.json').write_text('{"st":"open"}')
   else:nn+=test(J,i,t);(df/f'case{i:04d}.json').write_text('{"st":"NO"}')
  wt=df/'walsh';wt.mkdir();inp=df/'params'
  with inp.open('w')as f:go(sf,pr0,df,f)
  with inp.open()as f:out=subprocess.check_output([exe,wt],stdin=f,text=True)
  A=[list(map(int,l.split()))for l in out.splitlines()];assert [k for k,*v in A]==left and all(n==0 for k,u,v,w,n in A);tn=sum(o[1]for o in A);print(z,'left rows',len(idx),'integer tree passes',len(tr)-len(left),nn,'Walsh cases',len(left),'mod3 prefix probes',tn,'no survivors',flush=True);obs.append((len(tr)-len(left),len(left),tn))
 print('PASS: C7 exact-genuine seven cuts in six dimensions forces at least eight genuine cuts in all seven 5D folds',obs,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--pack':pack(sys.argv[2])
 else:run(sys.argv[1])

~~~~~~


<a id="item-d5ee410a5894"></a>

### astra_max_plane/six18_double_loss_price.py

~~~~~~py
"""Search exact dual separating full 4D minimum templates from a 6D/18-row sevenfold double contraction with an extra noncut loss. Only explicitly integer recomputed costs may count as NO."""
from six18_double_loss_sources import *
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from pathlib import Path
import json,ctypes,os,time
def run(ty,dr):
 dr=Path(dr);L=np.array(temps(Path(__file__).resolve().parent/'certificate_examples/four15_ten_cut_full_representatives.json'),dtype=int);W,pat,T,E,b=native(ty);s0=np.arange(1,64,dtype=int);D=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in E),[5,6,6]];wanted=set(L.ravel());keep=np.isin(pat,list(wanted));L2=np.c_[np.zeros(len(L),dtype=int),L];allpat=np.r_[pat[keep],np.zeros(len(W),dtype=int)];H=np.r_[W[keep],W&~b];flags=np.r_[T[keep],T].astype(np.int8);M=np.unpackbits(H[:,None].view('u1'),axis=1,bitorder='little')[:,1:];off=len(W[keep]);net=0;P={k:np.flatnonzero(allpat==k)for k in set(allpat.tolist())};ma=np.zeros(65536,dtype=int);Y=[];D0=set();cache=dr/f'{ty}-6d-shared';cache.mkdir(exist_ok=True);past=[json.load(open(f))for f in sorted(cache.glob('y*.json'))];pool=set()
 def oracle(y):
  # 8 byte subset sums, source split solely for row-specific prescribed four-shadow and the unknown erased vanisher.
  w=np.r_[0,y[:63]];B=np.zeros((8,256),dtype=np.int32);i0=np.arange(256,dtype=np.int32)
  for j in range(8):
   for i in range(8):B[j]+=w[8*j+i]*((i0>>i)&1)
  h=H.view('u1').reshape(-1,8);price=sum(B[j,h[:,j]]for j in range(8))+flags@y[63:];ind=[]
  for k,idx in P.items():
   if not len(idx):continue
   u=idx[int(np.argmax(price[idx]))];ma[k]=price[u];ind.append(int(u))
  pool.update(ind);return y@D-ma[L2].sum(axis=1)
 for y in past:D0|=set(np.where(oracle(np.array(y,dtype=np.int32))>0)[0])
 oracle(np.ones(66,dtype=np.int32));Y=past;HNO=0;cost=time.monotonic()
 for tt in range(len(L)):
  if tt in D0:continue
  F,cnt=np.unique(L2[tt],return_counts=True);look={k:j for j,k in enumerate(F)}
  for it in range(180):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(allpat[ids],F)];xx=np.c_[M[ids],flags[ids]];gg=np.array([look[k]for k in allpat[ids]]);nn=len(gg);eq=np.c_[(gg[:,None]==np.arange(len(F))).T,np.zeros(len(F))];aa=np.c_[-xx.T,-np.ones(66)];r=linprog(np.r_[np.zeros(nn),1.],A_ub=csc_matrix(aa),b_ub=-D,A_eq=csc_matrix(eq),b_eq=cnt,bounds=(0,None),method='highs',options={'presolve':True});assert r.success
   if r.fun<1e-7:HNO+=1;break
   y=np.maximum(0,np.rint(-r.ineqlin.marginals*2e6)).astype(np.int32);gap=oracle(y);hit=set(np.where(gap>0)[0])-D0
   if hit:
    (cache/f'y{len(Y):05d}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));Y.append(y);D0|=hit;print('exact solved',ty,tt,len(D0),'new',len(hit),'time',round(time.monotonic()-cost,1),flush=True)
   if tt in D0:break
  if tt%100==99:print('survey',tt,len(D0),HNO,flush=True)
 print('native complete',len(D0),'of',len(L),'relaxed feasible',HNO,flush=True)
if __name__=='__main__':run(*sys.argv[1:])

~~~~~~


<a id="item-8b32d1ea2052"></a>

### astra_max_plane/six18_double_loss_sources.py

~~~~~~py
"""Complete four-dimensional 15-row models as inputs for 6D two-fold uplift. Return actual 15-row labelled sets (not relaxed maximal traces) and raw seven-label source rows for the 223559 maximal hyperplanes."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
import numpy as np,sys,json
def temps(f):
 from four15_real_templates import run,E,V,C
 mp=[]
 for p in permutations(range(5)):
  a=[]
  for x in range(16):
   w=sum(1<<p[i]for i in range(5)if x>>i&1);a.append(min(w,31^w))
  mp.append(a)
 rows=set();L=json.load(open(f));d2=[((2,)+(1,)*9,10,run())]
 for g,n,B in L+d2:
  C0=[m for m,c in zip(C,g)for i in range(c)]
  for r in B:
   for point in mp:
    X=tuple(sorted(sum(1<<point[x]for x in V if m>>x&1)for m in C0+list(r)));assert len(X)==15;rows.add(X)
 assert len(rows)==1004;return sorted(rows)
def native(ty):
 P=Path(__file__).resolve().parent;D=[];V=[]
 for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines():
  d,_,*a=map(int,l.split());A=np.array(sorted(set(permutations(a))),dtype=np.int16);D.append(np.full(len(A),d,dtype=np.int16));V.append(A)
 D=np.concatenate(D);V=np.vstack(V);assert len(V)==223559;X=((np.arange(64)[:,None]>>np.arange(7))&1).T.astype(np.int16,copy=False);W=np.packbits(V@X==D[:,None],axis=1,bitorder='little').copy().view('<u8').ravel()
 E=[(0,1),(2,3)if ty=='M'else(1,2)];blocks=[(0,1),(2,3),(4,),(5,),(6,)]if ty=='M'else[(0,1,2),(3,),(4,),(5,),(6,)];Dg=[sum(1<<i for j,B in enumerate(blocks)if s>>j&1 for i in B)for s in range(16)];pat=np.zeros(len(V),dtype=np.int32)
 for j,s in enumerate(Dg[1:]):pat|=(((W>>s)&1).astype(np.int32)<<(j+1))
 T=[(V==0).sum(axis=1)==5];filt=np.ones(len(V),dtype=bool)
 for i,j in E:
  v=V[:,i]+V[:,j];p=np.delete(V,(i,j),axis=1);T.append(((v==0)+(p==0).sum(axis=1)==4)&((v==D)+(p==D[:,None]).sum(axis=1)==2));z=np.uint64(sum(1<<s for s in range(64)if ((s>>i^s>>j)&1)==0));filt&=(W&z)!=0
 if ty!='M':
  z=np.uint64(sum(1<<s for s in range(64)if ((s^s>>2)&1)==0));filt&=(W&z)!=0
 return W[filt],pat[filt],np.stack(T,axis=1)[filt],E,np.uint64(sum(1<<int(s)for s in Dg))
if __name__=='__main__':
 print('4D true templates',len(temps(sys.argv[1])),flush=True)
 for ty in ['M','A']:
  W,P,T,E,g=native(ty);print(ty,len(W),len(set(P)),'empty',int((P==0).sum()),flush=True)

~~~~~~


<a id="item-7c9979c1e25b"></a>

### astra_max_plane/six18_high_strata.py

~~~~~~py
"""Individually rerun archived six-cut spectra; completed exact zero is a negative, cap is unresolved. Spectra use true maximal six-cube catalog only; the wedge-only tail is separate."""
import sys,json,tempfile,subprocess
from pathlib import Path
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def work(lo,hi,sec,out):
 src=(S/'e6-typed.in').read_text().splitlines();out=Path(out);out.mkdir(exist_ok=True,parents=True)
 with tempfile.TemporaryDirectory(dir='/tmp')as tmp:
  w=Path(tmp);(w/'nonedge.bin').symlink_to(S/'nonedge.bin')
  for i in range(lo,min(hi,len(src))):
   loc=out/f'{i:04d}.json'
   if loc.exists():continue
   (w/'x').write_text(src[i]+'\n');raw=w/'w'
   try:
    p=subprocess.run([S/'edge5_excess',w/'x',raw,'6'],cwd=w,capture_output=True,text=True,timeout=sec,check=True);a=raw.read_text();lines=p.stdout.splitlines();assert lines[0].startswith('0 explicit excess/residual spectra')and lines[-1].startswith('TOTAL 1 strata with exact nonnegative excess');st='NO'if not a.strip()else 'spectrum'
   except subprocess.TimeoutExpired:
    st='open';a=''
   loc.write_text(json.dumps((st,a))); 
   if i%100==0 or st=='spectrum':print(i,st,flush=True)
if __name__=='__main__':work(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4])

~~~~~~


<a id="item-5d4e1a8d365d"></a>

### astra_max_plane/six18_localprice_typed.py

~~~~~~py
"""Project the ten sheet choices onto their five-dimensional trace (identical native trace grouped once). A family of finite exact outer prices bounds the maximum realizable supply of each trace; no common extension need be assumed across prices. Extra rows yield a conservative relaxation with far fewer integer variables."""
from six18_c7_shadow_typed import make
from five17_no_single_lift_replay import D as plist
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
import numpy as np,json,gzip,sys,time
from itertools import permutations
from collections import Counter
def pricegeom(src,pro):
 J,typ,raw=make(src,pro);z=np.load(src);d=z['req'];outside=d[31:];B=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little').astype(np.int16);unique,inv=np.unique(raw%np.uint64(1<<32),return_inverse=True);grp=[np.flatnonzero(inv==j)for j in range(len(unique))];S=np.array([i[0]for i in grp]);g=typ[S];orig=np.vstack([np.array(J['options'][str(j)])for j in sorted(set(typ))]);orig=orig[np.argsort(np.concatenate([np.flatnonzero(typ==j)for j in sorted(set(typ))]))];q0=np.stack([orig[v].max(axis=0)for v in grp]);# Independent outer requirement prices classes and scale exactly before storing, keep strongest duplicates.
 mm=np.array([np.array([sum(1<<p[i]for i in range(5)if s>>i&1)for s in range(32)])for p in permutations(range(5))]);W0=np.array(json.load(gzip.open(plist,'rt')));w=np.round(16*W0/W0.max(axis=1,keepdims=True)).astype(np.int16);W=np.unique(w[:,mm].reshape(-1,32),axis=0);rng=np.random.default_rng(8726);rng.shuffle(W);rhs=[];fs=[];ov=B[:,32:];ids=np.argsort(inv);starts=np.r_[0,np.cumsum([len(t)for t in grp])[:-1]];OV=ov[ids];tab={}
 for j in range(0,len(W),60):
  price=W[j:j+60];cc=OV@price.T;cc=np.maximum.reduceat(cc,starts,axis=0).astype(np.int32);rr=price@outside
  for v,b in zip(cc.T,rr):
   mn=int(v.min());v=v-mn;b=int(b)-10*mn
   if b<=0:continue
   k=v.astype(np.int16).tobytes()
   if k not in tab or tab[k][1]<b:tab[k]=(v,b)
 # retain first-order usually tight separation; all removed inequalities only relax problem
 for v,b in sorted(tab.values(),key=lambda t:(10*int(max(t[0]))-t[1],t[1]))[:430]:
  fs.append(v);rhs.append(b)
 F=np.column_stack([q0,*fs]);Gnew=J.copy();Gnew['options']={str(i):F[g==i].tolist()for i in range(len(J['options']))};Gnew['target']=J['target']+rhs;print('projected raw choices',len(raw),len(unique),'exact prices',len(W),len(tab),'kept',len(fs),flush=True);return Gnew
if __name__=='__main__':
 src,pro,rt=sys.argv[1:4];sec=float(sys.argv[4]);dr=Path(rt);out=dr/'shadows';out.mkdir(exist_ok=True,parents=True);J=pricegeom(src,pro);RR=Counter()
 for k in range(len(J['profiles'])):
  ct=json.load(open(dr/f'case{k:04d}.json'))
  if ct['st']=='NO':continue
  f=out/f'case{k:04d}.json'
  if f.exists()and json.load(open(f))['st']=='NO':continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));RR[z['st']]+=1;print(k,z['st'],z.get('nodes'),flush=True)
 print('RUN',RR,flush=True)

~~~~~~


<a id="item-d50f88a05ddc"></a>

### astra_max_plane/six18_orbits_lowmem.py

~~~~~~py
"""Semantics-preserving table compaction for the existing complete 6D edge-count spectrum generator. Fourier coefficients of a noncut low sheet are within [−23,23]. Permutation images use 16 nibble lookup tables rather than 8 byte tables (same 63-bit result)."""
from pathlib import Path
import sys
assert len(sys.argv)==2 and Path(sys.argv[1]).resolve()!=Path(__file__).resolve().parent.parent/'astra_cube6/small/edge5_orbits.cpp', 'provide only a NEW output file';
P=Path(__file__).parent.parent/'astra_cube6/small/edge5_orbits.cpp';s=P.read_text()
s=s.replace('#include <bits/stdc++.h>','\n'.join('#include <'+h+'>'for h in 'algorithm array vector iostream fstream map unordered_map unordered_set numeric cassert utility cstdint cstdlib string cmath'.split()))
s=s.replace('U H;array<int,42>F;','U H;array<signed char,42>F;').replace('vector<array<array<U,256>,8>>tab','vector<array<array<U,16>,16>>tab')
s=s.replace('for(int j=0;j<8;j++){r|=tab[p][j][x&255];x>>=8;}','for(int j=0;j<16;j++){r|=tab[p][j][x&15];x>>=4;}')
s=s.replace('array<array<U,256>,8>m{};for(int c=0;c<8;c++)for(int a=1;a<256;a++){int u=c*8+__builtin_ctz(a);','array<array<U,16>,16>m{};for(int c=0;c<16;c++)for(int a=1;a<16;a++){int u=c*4+__builtin_ctz(a);')
s=s.replace('int main(int ac,char**av){Ed=','int main(int ac,char**av){R.reserve(224000);tab.reserve(5040);per.reserve(5040);Ed=')
assert 'array<U,256>'not in s and 'x&255'not in s and 'array<signed char,42>'in s
Path(sys.argv[1]).write_text(s)

~~~~~~


<a id="item-058b2bb4cbff"></a>

### astra_max_plane/six18_sevencut_replay.py

~~~~~~py
"""Six actual cuts impossible in any real 6D/18-sheet/7-cover. Cold catalog and maximal orbit walk; optional --reuse-established-six uses the converged 4271 input as a checkpoint, still checks EVERY terminal against native nonnegative excess and true wedges."""
from pathlib import Path
import subprocess,sys,os,shutil,json
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w,quick):
 w=Path(w).resolve();w.mkdir(exist_ok=True,parents=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 def run(cmd,cwd=None,fd=None):
  return subprocess.run(list(map(str,cmd)),cwd=cwd or w,env=env,stdout=fd,check=True)
 def compile(src):
  f=w/src.stem
  if not f.exists()or f.stat().st_mtime<src.stat().st_mtime:
   sp=w/(f.stem+'-build.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run(['c++','-O2','-std=c++17','--param','ggc-min-expand=15','--param','ggc-min-heapsize=8000',sp,'-o',f])
  return f
 if quick:
  shutil.copy(S/'classes.txt',w/'classes.txt');run([compile(P.parent/'astra_cube6/small8proof/catalog.cpp')]);shutil.copy(S/'e6-typed.in',w/'spec')
 else:
  run([sys.executable,P/'six18_truecut_replay.py',w]);run([compile(S/'edge5_orbits.cpp'),6,'spec']);assert (w/'spec').read_text()==(S/'e6-typed.in').read_text()
 ex=compile(S/'edge5_excess.cpp');assert len((w/'spec').read_text().splitlines())==4271
 with (w/'terminal.log').open('w')as f:run([ex,'spec','high.cert',6],fd=f)
 assert (w/'high.cert').read_text()==''and'TOTAL 4271 strata with exact nonnegative excess 0' in (w/'terminal.log').read_text()
 # independent mathematical entry: exact 63-point low-wedge cells.
 wp=w/'wprofiles.json';run([sys.executable,P/'six18_cut_bands.py',6,wp]);from six18_wedge6 import rows,D0,E0;B=(3,9,12);wd=(1,5,10)
 all0=json.loads(wp.read_text());ret=[]
 for e,sc in all0:
  dic={tuple(s):n for s,n in sc}
  if wd not in dic:continue
  assert dic.pop(wd)==1;dic.pop(B);L=tuple(sorted(s for s,n in dic.items()for _ in range(n)));ret.append((tuple(e),L))
 assert len(all0)==521 and sorted(ret)==sorted((e,tuple(sorted(L)))for e,L in rows)
 ww=w/'wedge';run([sys.executable,P/'six18_wedge6_native.py',ww]);assert len((ww/'all.in').read_text().splitlines())==18
 with (ww/'end.log').open('w')as f:run([ex,'all.in','w.result',6],ww,f)
 assert (ww/'w.result').read_text()==''and'TOTAL 18 strata with exact nonnegative excess 0' in(ww/'end.log').read_text()
 # Alternate terminal: regardless of C++ pivot, enumerates all direct pair-star budgets in a different coordinate system.
 script=ww/'independent.py';t=(S/'five_terminal_independent.py').read_text();t=t.replace("'e5-typed.in'","'all.in'").replace('2*z-13+q','2*z-12+q').replace('2*z-(13-q)','2*z-(12-q)').replace("stats['codeg']==5576 and stats['triple']==78","stats['codeg']==54 and stats['triple']==0");script.write_text(t);run([sys.executable,script],ww)
 print('PASS actual six-cube 18/7 has at least seven genuine cuts. Geometric lower bound, not a statement of sharpness.',flush=True)
if __name__=='__main__':main(sys.argv[1],'--reuse-established-six'in sys.argv[2:])

~~~~~~


<a id="item-be5a6e784086"></a>

### astra_max_plane/six18_shadow_catalog.py

~~~~~~py
"""All category-preserving upper masks for native 6D sheets on a marked fold to 5D. For every genuine noncut shadow, an upper mask whose shadow is still noncut. Direct 6D maximal normals + intersections of two exceptional cut-shadow rows; at most 40 exceptional parents. Packed bit s = ordinary Boolean point s of 6cube, x5 split coordinate, x0..4 others, x6 augmented reference."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
import numpy as np
from five7_cut_frontier import gen
P=Path(__file__).parent
E=list(combinations(range(6),2));N=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=np.int16)
def sid(v):
 return sum(1<<int(j)for j in np.flatnonzero(v))
def cutmasks():
 return [sid(N[:,i]^N[:,j]if j!=5 else N[:,i])for i,j in E]
@cache
def masks():
 # All native six-dimensional maximal non-origin hyperplanes: expand S6 on ordinary six coordinates.
 A=[];yy=np.array([[s>>i&1 for i in range(6)]for s in range(64)],dtype=np.int16);W=P.parent/'astra_clifton4/real_orbits6.tsv';
 for l in W.read_text().splitlines():
  d,*a,mm=map(int,l.split());v=np.array(list(set(permutations(a))),dtype=np.int16);h=np.packbits(v@yy.T==d,axis=1,bitorder='little').copy().view('<u8').ravel();A.extend(map(int,h))
 A=set(A);assert len(A)==223559
 cuts=set(cutmasks());exc=[g for g in A if(g&0xffffffff)in cuts];all0={g for g in A if(g&0xffffffff)not in cuts and(g&0xffffffff)};tiny=set()
 for g,h in combinations(exc,2):
  if(g&0xffffffff)==(h&0xffffffff):continue
  m=g&h
  if(m>>32)and m&0xffffffff:tiny.add(m)
 # For raw parents with no off-slab support, any cut-preserving 5D maximum is a valid upper mask. With any off-slab point, distinct maximum extension suffices as in the short proof.
 B,C,_=gen();tiny.update(sid(np.r_[False,a.astype(bool)])for a in B[~C.astype(bool)])
 all0.update(tiny);assert all((g&0xffffffff)not in cuts for g in all0);print('6D maxima',len(A),'cut-shadow exceptional',len(exc),'subtrace masks',len(tiny),'raw upper library',len(all0),flush=True)
 return np.array(sorted(all0),dtype=np.uint64),exc
if __name__=='__main__':masks()

~~~~~~


<a id="item-9477b83fa3f2"></a>

### astra_max_plane/six18_shadow_layers.py

~~~~~~py
"""Exact normalized-parent shadow census; below the native 5D c=7 budget every selected row needs at least five shadow hits, and residual 3-layer patterns are small enough to enumerate without assuming projected maximality."""
from six18_shadow_catalog import masks,E,N,P
from itertools import combinations
import numpy as np,json,sys,time
def build():
 raw,exc=masks();bb=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little').astype(np.int16);K=np.array([min(s.bit_count(),6-s.bit_count())for s in range(32)]);X=np.array([K==i for i in (1,2,3)]).T;Z=bb[:,:32]@X;H={}
 for i,ss in enumerate(map(tuple,Z)):H.setdefault(ss,[]).append(i)
 return raw,bb,H
def profiles(H,c):
 U=sorted(H,key=lambda x:(sum(x),x));N=17-c;D=np.array((6,15,10))*7-np.array((2,8,6))*c;W=np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,1),(2,1,3),(3,2,3),(5,2,1),(0,1,1),(1,2,3),(2,3,1)],dtype=int);V=np.asarray(U)@W.T;R=D@W.T;M=np.maximum.accumulate(V[::-1],axis=0)[::-1];Q=[];sol=[];vis=0
 def dfs(i,n,d):
  nonlocal vis
  if n==0:
   if d.max()<=0:sol.append(([int(-q)for q in d[:3]],Q.copy()))
   return
  if i==len(U)or np.any(d>n*M[i]):return
  for j in range(n+1):
   if j:Q.append((i,j))
   dfs(i+1,n-j,d-j*V[i])
   if j:Q.pop()
 dfs(0,N,R);print('shadow size signatures',len(U),'active',len({j for e,ss in sol for j,n in ss}),'c',c,'full layer profiles',len(sol),flush=True);return U,sol
if __name__=='__main__':
 raw,B,H=build();U,r=profiles(H,7);print(U,flush=True);print('surviving',sorted({U[j]for e,s in r for j,n in s}),flush=True);open(sys.argv[1],'w').write(json.dumps([[list(map(int,x))for x in U],r],separators=(',',':')))

~~~~~~


<a id="item-48477da9e7ae"></a>

### astra_max_plane/six18_shadow_mod.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;using Arr=array<int,15>;using U=unsigned;int pc(U x){return __builtin_popcount(x);}int par(int x){return pc(x)%2;}
vector<int> E,s1,s3,pm;Arr B[15],iv[15];struct Row{U mask;Arr f4,f2,shift;int top;};struct O{int y1,y2;vector<int>v;};vector<O>odd;map<int,vector<Row>>low;vector<int>types,ng,es;int nd;long long nodes,after,tests,sol;FILE*out;
Arr line(const Arr&v){Arr h{};for(int i=0;i<15;i++){for(int j=0;j<15;j++)h[i]+=iv[i][j]*v[j];h[i]=(h[i]%3+3)%3;}return h;}
pair<int,int> pa(const Arr&v){int a=0,b=0;for(int i=0;i<15;i++){if(v[i]==1)a|=1<<i;if(v[i]==2)b|=1<<i;}return {a,b};}
void makeodd(int k,int b,vector<int>&y){if(k==es[0]+es[2]){Arr x{};for(int s:y)for(int i=0;i<15;i++)x[i]+=par(s&E[i]);auto [a,b]=pa(line(x));odd.push_back({a,b,y});return;}auto&v=k<es[0]?s1:s3;if(k==es[0])b=0;for(int i=b;i<(int)v.size();i++){y.push_back(v[i]);makeodd(k+1,i,y);y.pop_back();}}
void exact(Arr&x,const O&o,const vector<const Row*>&L){tests++;Arr c{};for(int i=0;i<15;i++){int w=7;for(auto q:L)w+=q->f4[i];for(int s:o.v)w-=1-2*par(s&(63^E[i]));for(int j=0;j<15;j++)w-=x[j]*(1-2*par(pm[j]&(63^E[i])));if(w<0||w%12)return;c[i]=w/12;}int sum=0;for(int z:c)sum+=z;if(sum!=nd)return;for(int i=0;i<15;i++){int w=7;for(auto q:L)w+=q->f2[i];for(int s:o.v)w-=1-2*par(s&E[i]);for(int j=0;j<15;j++){w-=x[j]*(1-2*par(pm[j]&E[i]));if(!(E[i]&E[j]))w+=4*c[j];}if(w%8)return;}
sol++;for(auto q:L)fprintf(out,"%u ",q->mask);fprintf(out,"|");for(int s:o.v)fprintf(out," %d",s);for(int j=0;j<15;j++)for(int it=0;it<x[j];it++)fprintf(out," %d",pm[j]);fprintf(out," |");for(int z:c)fprintf(out," %d",z);fprintf(out,"\n");}
void extra(int k,int start,Arr&x,const O&o,const vector<const Row*>&L){if(!k){exact(x,o,L);return;}for(int j=start;j<15;j++){x[j]+=3;extra(k-1,j,x,o,L);x[j]-=3;}}
void check(const vector<const Row*>&L){int t=7;Arr w{};for(auto q:L){t+=q->top;for(int i=0;i<15;i++)w[i]+=q->shift[i];}if(t!=es[1]-es[0]-es[2])return;auto [a,b]=pa(line(w));int f=(1<<15)-1,c=f^a^b;for(auto&o:odd){nodes++;int x=o.y1,y=o.y2,z=f^x^y;int u=(c&x)|(a&z)|(b&y),v=(c&y)|(b&z)|(a&x);int rem=es[1]-pc(u)-2*pc(v);if(rem<0||rem%3)continue;after++;Arr J{};for(int j=0;j<15;j++)J[j]=((u>>j)&1)+2*((v>>j)&1);extra(rem/3,0,J,o,L);}}
void dfs(int k,int j,vector<const Row*>&l){if(k==(int)types.size()){check(l);return;}if(!k||types[k]!=types[k-1])j=0;auto&vv=low[types[k]];for(int q=j;q<(int)vv.size();q++){l.push_back(&vv[q]);dfs(k+1,q,l);l.pop_back();}}
int main(int ac,char**av){int m;cin>>m;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int t=1<<i|1<<j;E.push_back(t);pm.push_back(min(t,63^t));}for(int s=1;s<32;s++){int k=min(pc(s),6-pc(s));if(k==1)s1.push_back(s);if(k==3)s3.push_back(s);}int gg[15][30]={};for(int i=0;i<15;i++)for(int j=0;j<15;j++){gg[i][j]=par(E[i]&pm[j]);gg[i][15+j]=(i==j);}for(int j=0;j<15;j++){int q=j;while(!gg[q][j])q++;for(int k=0;k<30;k++)swap(gg[j][k],gg[q][k]);int a=gg[j][j];for(int k=0;k<30;k++)gg[j][k]=(gg[j][k]*a)%3;for(int i=0;i<15;i++)if(i!=j){int u=gg[i][j];for(int k=0;k<30;k++)gg[i][k]=(gg[i][k]-u*gg[j][k]+9)%3;}}for(int i=0;i<15;i++)for(int j=0;j<15;j++)iv[i][j]=gg[i][j+15];
for(int i=0;i<m;i++){int id;U b;cin>>id>>b;Row r{};r.mask=b;for(int s=1;s<32;s++)if(b>>s&1){r.top+=1-2*par(s);for(int j=0;j<15;j++){r.f2[j]+=1-2*par(s&E[j]);r.f4[j]+=1-2*par(s&(63^E[j]));}}for(int j=0;j<15;j++)r.shift[j]=(r.top-r.f4[j])/2;low[id].push_back(r);}int np;cin>>np;for(int q=0;q<np;q++){int o,k,ns;cin>>o;es.resize(3);for(auto&t:es)cin>>t;cin>>nd>>ns;types.resize(ns);for(auto&t:types)cin>>t;out=fopen((string(av[1])+"/p"+to_string(o)+".txt").c_str(),"w");nodes=after=tests=sol=0;vector<int>u;odd.clear();makeodd(0,0,u);vector<const Row*>z;dfs(0,0,z);fclose(out);cout<<o<<" "<<nodes<<" "<<after<<" "<<tests<<" "<<sol<<endl;}}

~~~~~~


<a id="item-3553577a1d72"></a>

### astra_max_plane/six18_shadow_mod_input.py

~~~~~~py
from pathlib import Path
import sys,numpy as np,json
def go(src,pro,dr,fd):
 R=np.unique(np.load(src)['raw']%np.uint64(1<<32)).astype(np.uint32);Z=np.unpackbits(R.view(np.uint8).reshape(-1,4),axis=1,bitorder='little');T,K=json.load(open(pro));li={tuple(x):j for j,x in enumerate(T)};sigs=Z@np.array([[int(min(s.bit_count(),6-s.bit_count())==i)for i in (1,2,3)]for s in range(32)]);lo=[(li[tuple(x)],h)for h,x in zip(R,sigs)if x.sum()<12];print(len(lo),file=fd)
 for j,h in lo:print(j,int(h),file=fd)
 rem=[int(p.stem[4:])for p in sorted(Path(dr).glob('case*.json'))if json.load(open(p))['st']=='open'];print(len(rem),file=fd)
 for k in rem:
  e,ss=K[k];l=[j for j,m in ss if sum(T[j])<12 for _ in range(m)];assert all(T[j]==[3,6,3]for j,m in ss if sum(T[j])>=12);print(k,*e,10-len(l),len(l),*l,file=fd)
if __name__=='__main__':go(*sys.argv[1:4],sys.stdout)

~~~~~~


<a id="item-9a438504f328"></a>

### astra_max_plane/six18_singlefold_price.py

~~~~~~py
"""Fractional small-orbit audit: marked true cut in a 6D 18/7. Count other rows whose restrictions become true 5D cuts, respecting native on/off layer masses. First models normalized 6D maximal+wedges only (cost may grow for a preserved raw restricted trace); do not infer an unconditional negative without remedy."""
from six18_cut_bands import C,P
import numpy as np
from itertools import combinations
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from collections import Counter
Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)]);S=Z.sum(axis=1);B=np.eye(5,dtype=int)[np.maximum(0,S-1)];B[0]=0;V=np.eye(3,dtype=int)[np.minimum(S,5-S)];rec={};meta={};tot=0
for d,w,*a in C:
 for j,k in combinations(range(7),2):
  aa=[a[i]for i in range(7)if i not in(j,k)];p,q=a[j],a[k];z=Z@aa;on=z==d;off=z+p==d;native=np.r_[on@B,off@V];cc=bool(sorted(aa+[p+q])==[0]*4+[d]*2);cc6=sorted(a)==[0]*5+[d]*2
  if not on.any():continue
  # maximal fallback in no-local-cut class if this pattern restricts to cut: retain all off-cut points (extremal relaxation), but assume restricted proper subtrace occupies a genuine affine slice of 4-cube. This LP is optimistic even for arbitrary actual sheets.
  key=(tuple(native),int(cc),int(cc6));rec[key]=1;meta[key]=(d,*aa,p,q)
H=sorted(rec);V=np.array([q for q,c,c6 in H]);cut=np.array([c for q,c,c6 in H]);c6=np.array([c6 for q,c,c6 in H]);D=np.r_[7*B.sum(axis=0),6*np.bincount(np.minimum(S,5-S))];M=np.r_[V.T,c6[None,:]];need=np.r_[D,6];z=linprog(cut,A_ub=-M,b_ub=-need,A_eq=np.ones((1,len(V))),b_eq=[17],bounds=(0,None));print('normalized six-dimensional real sheets',len(H),'simple fractional local-count optimum',z.fun,'y',z.ineqlin.marginals,'types',[(H[i],v)for i,v in enumerate(z.x)if v>.00001],flush=True)

~~~~~~


<a id="item-f42390f8df34"></a>

### astra_max_plane/six18_truecut_replay.py

~~~~~~py
"""Cold replay for every six-dimensional true 18-row sevenfold multicover requiring >=6 actual cuts. Native maximal enumeration, actual five-cut Walsh obstruction, then wedge exception; no floating estimates."""
from pathlib import Path
import os,sys,tempfile,subprocess,numpy as np,shutil
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def main(w):
 w.mkdir(exist_ok=True,parents=True)
 def run(c):
  z=subprocess.run([str(s)for s in c],cwd=w,env=env,text=True,capture_output=True,check=True);print(z.stdout.strip(),flush=True);return z
 def compile(src):
  f=w/src.stem
  if not f.exists()or f.stat().st_mtime<src.stat().st_mtime:
   tmp=w/(src.stem+'-portable-includes.cpp');inc='\n'.join('#include <'+s+'>' for s in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator'.split());tmp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));run([os.environ.get('CXX','c++'),'-O2','-std=c++17',tmp,'-o',f])
  return f
 listfile=compile(S/'enumerate_maximal.cpp');V=[s for s in range(1,128)if s.bit_count()<=3];z=subprocess.run([listfile,'6'],cwd=w,capture_output=True,text=True,check=True);assert 'traces=223559' in z.stderr;classes={}
 for l in z.stdout.splitlines():
  d,*a,_=map(int,l.split());v=tuple(sorted(a+[2*d-sum(a)]));classes[d,v]=sum((10,2,1)[s.bit_count()-1]for s in V if sum(v[i]for i in range(7)if s>>i&1)==d)
 txt=''.join(' '.join(map(str,[d,w0,*v]))+'\n'for(d,v),w0 in sorted(classes.items(),key=lambda z:(-z[1],z[0][0],z[0][1])));assert len(classes)==243 and txt==(S/'classes.txt').read_text();(w/'classes.txt').write_text(txt);run([compile(P.parent/'astra_cube6/small8proof/catalog.cpp')])
 # Previously developed strict maximalized bounds: same source/normalized columns regenerated above.
 for k,pn in [(4,'edge4_orbits'),(5,'edge5_orbits')]:
  spec=w/f'e{k}-typed.in';z=run([compile(S/(pn+'.cpp')),k,spec]);assert f'moment-admissible strata {12 if k==4 else 14}'in z.stdout
  if k==4:
   shutil.copy(S/'edge4_congruences.py',w);z=run([sys.executable,w/'edge4_congruences.py',spec]);assert 'PASS:'in z.stdout
  else:
   out=w/'e5none';z=run([compile(S/'edge5_excess.cpp'),spec,out,5]);assert not out.read_text().strip()and 'labeled spectra 0' in z.stdout
   shutil.copy(S/'five_terminal_independent.py',w);z=run([sys.executable,w/'five_terminal_independent.py']);assert 'PASS independent' in z.stdout
 for p in (3,4,5):
  run([sys.executable,P/'six18_cut_bands.py',p,w/f'wedge{p}.json'])
 import json
 from six18_cut_bands import C,H
 wd=(1,5,10);assert not json.loads((w/'wedge3.json').read_text())
 assert all(not any(tuple(s)==wd for s,n in pr)for e,pr in json.loads((w/'wedge4.json').read_text()))
 pp=[(tuple(e),tuple((tuple(s),n)for s,n in pr))for e,pr in json.loads((w/'wedge5.json').read_text())if any(tuple(s)==wd for s,n in pr)];D=(4,4,12);E=(5,0,10);B=(3,9,12)
 assert pp==[((0,6,9),((wd,1),(B,10),(D,2))),((1,2,7),((wd,1),(E,1),(B,10),(D,1))),((0,7,7),((wd,1),(E,1),(B,11)))]
 run([sys.executable,P/'six18_wedge5.py']);print('PASS all-real at least 6 actual cut sheets',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]).resolve())

~~~~~~


<a id="item-4dca57168008"></a>

### astra_max_plane/six18_wedge5.py

~~~~~~py
"""Exclude the three residual wedge-positive spectra independent of the five actual cuts; a wedge has no Fourier coefficient of order 4 or 6. 7 native labels, signed Walsh normalization over 63 folded points."""
from six18_cut_bands import *
from itertools import permutations,product
from math import comb
PP=list(combinations(range(7),2));TT=[tuple(i for i in range(7)if not(q>>i&1))for q in range(128)if q.bit_count()==4];ds=np.array([[s>>i&1 for i in range(7)]for s in range(1,64)])
F4=Ms[0];F6=np.array([[1-2*((s&(127^(1<<i))).bit_count()%2)for s in range(1,64)]for i in range(7)])
def arr(s,n):
 j=H[s][0];d,w,*a=C[j];obs=[tuple(a)] if n==0 else sorted(set(permutations(a)));return [(F4@(ds@v==d),F6@(ds@v==d))for v in obs]
D0=(4,4,12);E0=(5,0,10)
def comps(s,n):
 if not s:yield (0,)*n;return
 if n==1:yield(s,);return
 for i in range(s+1):
  for c in comps(s-i,n-1):yield (i,)+c
def ok(A,B,C,s4,s6):
 h=B-A-C;R=[s4[j]+2*h-s6[list(t)].sum() for j,t in enumerate(TT)]
 if any(r%4 for r in R)or any((v-h)%2 for v in s6):return 0
 R=[r//4 for r in R];bmod=[(sum(r for r,t in zip(R,TT)if i in t)-B)%3 for i in range(7)];rr=[sum(r for r,t in zip(R,TT)if i in t and j in t)for i,j in PP];k=(s6-h)//2;rem=2*B-sum(bmod)
 if rem<0 or rem%3:return 0
 for q in comps(rem//3,7):
  b=[3*x+int(z) for x,z in zip(q,bmod)]
  if max(b)>B:continue
  for a in comps(A,7):
   c=np.array(b)-a+k
   if min(c)<0 or max(c)>C:continue
   lo=[0]*7;hi=[0]*7
   for l,(i,j)in enumerate(PP):
    res=(b[i]+b[j]-2*c[i]-2*c[j]-rr[l])%3;left=max(0,c[i]+c[j]-C);right=min(c[i],c[j]);left+=(res-left)%3;right-=(right-res)%3
    if left>right:break
    lo[i]+=left;lo[j]+=left;hi[i]+=right;hi[j]+=right
   else:
    if min(2*c-lo)>=0 and min(hi-2*c)>=0:return 1
 return 0
def five():
 for e,other in [((0,6,9),(D0,D0)),((1,2,7),(E0,D0)),((0,7,7),(E0,))]:
  st=Counter()
  for s in product(*(arr(x,i)for i,x in enumerate(other))):
   s4=7+sum(x[0]for x in s);s6=7+sum(x[1]for x in s);st['all']+=1
   if max(abs(s6))>sum(e):continue
   # no positive high frame, every 4-character congruent to s4 modulo24; each negative high frame reduces by exactly 24 on one four-set.
   n=13-1-len(s);lo=np.maximum(0,(s4-sum(e)+23)//24);hi=(s4+sum(e))//24
   if np.any(hi<lo)or lo.sum()>n or hi.sum()<n:continue
   st['walsh']+=1
   if ok(*e,s4,s6):st['residue']+=1
  print('excess',e,'cases',st,flush=True)
  assert st['residue']==0
if __name__=="__main__":five()

~~~~~~


<a id="item-a6ff6d953af9"></a>

### astra_max_plane/six18_wedge6.py

~~~~~~py
"""Complete high-coefficient excess filters in the wedge-positive, exactly six-genuine-cut 6D branch; a surviving excess vector is NOT a cover."""
from six18_wedge5 import *
import json
A0=(4,8,4);A1=(4,1,6);A2=(5,5,0)
rows=[((0,2,17),(D0,D0,D0)),((0,3,15),(D0,E0)),((0,6,9),(D0,D0,A0)),((1,2,7),(D0,E0,A0)),((0,7,7),(E0,A0)),((0,0,9),(E0,A1)),((0,8,5),(D0,A2))]
def main(lo,hi):
 for ix,(e,L)in enumerate(rows):
  if not lo<=ix<hi:continue
  fixed=sorted(L,key=lambda s:-len(arr(s,1)));st=Counter();n=11-len(L);states=set()
  for s in product(*(arr(x,i)for i,x in enumerate(fixed))):
   s4=7+sum(v[0]for v in s);s6=7+sum(v[1]for v in s);st['all']+=1
   if max(abs(s6))>sum(e):continue
   lb=np.maximum(0,(s4-sum(e)+23)//24);ub=(s4+sum(e))//24
   if any(ub<lb)or sum(lb)>n or sum(ub)<n:continue
   st['block']+=1
   if ok(*e,s4,s6):st['passing']+=1;states.add((tuple(s4),tuple(s6)))
  print(ix,e,dict(st),'distinct surviving spectra',len(states),flush=True)
if __name__=='__main__':import sys;main(int(sys.argv[1]),int(sys.argv[2]))

~~~~~~


<a id="item-92814ffd2649"></a>

### astra_max_plane/six18_wedge6_native.py

~~~~~~py
"""Generate exact 4/6-Walsh and labelled-excess candidate systems for the seven true wedge profiles at p=6. Does not assume orientations of the true cuts or wedge; their high Walsh coefficients vanish."""
from six18_wedge6 import *
from pathlib import Path
from functools import cache
import sys,json
orig=Path(__file__).resolve().parent.parent/'astra_cube6/small';V=sorted(s for s in range(1,128)if s.bit_count()<=3);Y=np.array([[(s>>j)&1 for j in range(7)]for s in V]);FF=[s for s in range(1,128)if s.bit_count()in(4,6)]
@cache
def orient(s,allp):
 ids=H[s];assert len(ids)==1;d,w,*a=C[ids[0]];per=sorted(set(permutations(a)))if allp else [tuple(a)];res=[]
 for b in per:
  f=(Y@b==d);mask=sum(1<<j for j in np.flatnonzero(f).tolist());h=ds@b==d;res.append((mask,F4@h,F6@h))
 return res
def make(out):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);init=np.fromfile(orig/'nonedge.bin',dtype='<u8');si={int(h):j for j,h in enumerate(init)};wd=C[-1];d,_,*aa=wd;h=Y@aa==d;s0=sum(1<<j for j in np.flatnonzero(h).tolist());assert s0 not in si and not any(F4@(ds@aa==d)) and not any(F6@(ds@aa==d));si[s0]=len(init);np.r_[init,np.uint64(s0)].tofile(out/'nonedge.bin')
 with (out/'all.in').open('w')as f:
  for ix,(e,L)in enumerate(rows):
   fixed=sorted(L,key=lambda s:-len(orient(s,True)));n=11-len(L);st=Counter();seen=set()
   for z in product(*(orient(s,i!=0)for i,s in enumerate(fixed))):
    s4=7+sum(v[1]for v in z);s6=7+sum(v[2]for v in z);st['generated']+=1
    if max(abs(s6))>sum(e):continue
    a=np.maximum(0,(s4-sum(e)+23)//24);b=(s4+sum(e))//24
    if np.any(a>b)or sum(a)>n or sum(b)<n:continue
    if not ok(*e,s4,s6):continue
    ks=tuple(map(int,s4))+tuple(map(int,s6));st['passes']+=1
    if ks in seen:continue
    seen.add(ks);ids=[si[s0]]+[si[v[0]]for v in z];print(len(ids),sum(e),0,*ids,*([0]*70),*map(int,s6[::-1]),file=f)
   print(ix,e,dict(st),'spectra',len(seen),flush=True)
if __name__=='__main__':make(sys.argv[1])

~~~~~~


<a id="item-9ea6949b24b1"></a>

### astra_max_plane/six_lowered_single_ls.cpp

~~~~~~cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;struct H{U a,b;int den,c[8];};vector<H>A;mt19937_64 rng;int k,m,steps,cap,cutcap;
int ri(int n){return rng()%n;}int pc(U v){return __builtin_popcountll(v);}
int main(int argc,char**argv){if(argc<7)return 2;k=atoi(argv[1]);m=atoi(argv[2]);rng.seed(atoll(argv[3]));steps=atoi(argv[4]);cutcap=atoi(argv[5]);string prefix=argv[6];H s;while(cin>>s.a>>s.b>>s.den){for(int&i:s.c)cin>>i;if(!s.c[6])A.push_back(s);}int Wp[128]{};int N=A.size();vector<int> t(128),u(N),plane(m);vector<int> pts[10000];vector<bool> cut(N);for(int i=0;i<N;i++){for(int j=1;j<128;j++)if((j<64?A[i].a>>(j):A[i].b>>(j-64))&1)pts[i].push_back(j);cut[i]=pts[i].size()==64;}
auto K=[&](int j){return j==64?0:((j&63)==1?k-1:k);};auto add=[&](int i,int delta){u[i]+=delta;for(int s:pts[i])t[s]+=delta;};auto def=[&]{int d=0;for(int j=1;j<128;j++)d+=max(0,K(j)-t[j]);return d;};vector<int>bestp;int best=999,stale=0,rc=0;vector<int> taboo(N,-99);
for(int it=0;it<steps;it++){
 if(!it||stale>4000){fill(t.begin(),t.end(),0);fill(u.begin(),u.end(),0);fill(taboo.begin(),taboo.end(),-99);stale=0;rc++; fill(Wp,Wp+128,1); for(int j=0;j<m;j++){int y;if(!bestp.empty()&&ri(3)>0)y=bestp[j];else do{y=ri(N);}while(cut[y]&&u[y]>=cutcap);plane[j]=y;add(y,1);}}
 int ix=ri(m);
 if(it%9){int sz=0,largest=INT_MIN;for(int h=0;h<m;h++){int d=0;for(int j:pts[plane[h]])d-=t[j]<=K(j)?Wp[j]+3:0;d+=ri(3);if(d>largest){largest=d;sz=1;ix=h;}else if(d==largest&&ri(++sz)==0)ix=h;}}
 int old=plane[ix];add(old,-1);U az=0,bz=0,az2=0,bz2=0,aw=0,bw=0,aa=0,bb=0;
 U u0[7]{},u1[7]{}; int strength=1+ri(4);for(int j=1;j<128;j++){U b=U(1)<<(j%64);int h=t[j]; if(h<K(j)){for(int bit=0;bit<7;bit++)if((Wp[j]>>bit)&1)(j<64?u0[bit]:u1[bit])|=b;}if(h<K(j))(j<64?az:bz)|=b;if(h<K(j)-1)(j<64?az2:bz2)|=b;if(h==K(j))(j<64?aw:bw)|=b;if(ri(3)==0){if(h<=K(j))(j<64?aa:bb)|=b;}}
 int high=-1000000,ties=0,y=0;int pz=stale>300?9:14,pw=ri(5);int noise=stale%1000>880?7:1;bool kick=stale>100&&ri(20)==0;
 for(int i=0;i<N;i++){if(i==old||taboo[i]>it||cut[i]&&u[i]>=cutcap)continue;auto a=A[i].a,b=A[i].b;int z=(pc(a&az)+pc(b&bz))*pz+(pc(a&az2)+pc(b&bz2))*strength+(pc(a&aw)+pc(b&bw))*pw+(pc(a&aa)+pc(b&bb))*noise;for(int bit=0;bit<7;bit++)z+=(pc(a&u0[bit])+pc(b&u1[bit]))*(1<<bit)*2;if(kick)z+=ri(80);if(z>high){high=z;ties=1;y=i;}else if(z==high&&ri(++ties)==0)y=i;}
 plane[ix]=y;add(y,1);taboo[old]=it+1+ri(5);int d=def();stale++; if(it%27==26){for(int j=1;j<128;j++)if(t[j]<K(j))Wp[j]=min(126,Wp[j]+3);if(it%513==512)for(int j=1;j<128;j++)Wp[j]=max(1,(Wp[j]*3)/5);}if(d<best){best=d;bestp=plane;stale=0;cerr<<"new "<<k<<" "<<m<<" "<<it<<" "<<d<<" "<<rc<<"\n";ofstream o(prefix);o<<d<<"\n";for(int i:plane){o<<A[i].den;for(int c:A[i].c)o<<" "<<c;o<<"\n";}if(!d)return 0;}
}
}

~~~~~~


<a id="item-931a0163aa50"></a>

### astra_max_plane/ten_cutless_fan.cpp

~~~~~~cpp
// From integral orbit columns, verify ALL auxiliary cone inequalities directly and exhaust integer choices.
// No reliance on correctness/completeness of the supplied fan, which merely accelerates this search.
#include<bits/stdc++.h>
using namespace std;using Z=long long;using V=array<Z,5>;Z D(V a,V b){Z t=0;for(int j=0;j<5;j++)t+=a[j]*b[j];return t;}
int n;V Y;vector<V>A;vector<vector<V>>F;Z den;array<V,5>iv;long long calls;vector<int>x,ans;
bool rec(int i,V r){calls++;if(i==n-5){for(int j=0;j<5;j++){Z v=D(iv[j],r);if(v<0||v%den)return false;x[n-5+j]=v/den;}ans=x;return true;}
 Z lo=0,hi=1LL<<30;for(int j=0;j<5;j++)if(A[i][j])hi=min(hi,r[j]/A[i][j]);for(auto f:F[i+1]){Z t=D(f,A[i]),v=D(f,r);if(!t){if(v<0)return false;}else if(t>0){if(v<0)return false;hi=min(hi,v/t);}else if(v<0)lo=max(lo,(-v-t-1)/-t);}
 for(Z z=lo;z<=hi;z++){x[i]=z;V s=r;for(int j=0;j<5;j++)s[j]-=z*A[i][j];if(rec(i+1,s))return true;}return false;}
int main(int ac,char**av){cin>>n;for(auto&v:Y)cin>>v;A.resize(n);F.resize(n-4);x.resize(n);for(auto&a:A)for(auto&v:a)cin>>v;for(int i=0;i<=n-5;i++){int z;cin>>z;F[i].resize(z);for(auto&f:F[i]){for(auto&v:f)cin>>v;for(int j=i;j<n;j++)assert(D(f,A[j])>=0);}}cin>>den;for(int i=0;i<5;i++){for(auto&x:iv[i])cin>>x;for(int j=0;j<5;j++)assert(D(iv[i],A[n-5+j])==(i==j?den:0));}for(int a=1;a<ac;a++){int q=atoi(av[a]);V r=Y;for(auto&z:r)z*=q;calls=0;bool yes=rec(0,r);cout<<q<<" "<<yes<<" depth-nodes "<<calls;if(yes){V t{};for(int i=0;i<n;i++)for(int j=0;j<5;j++)t[j]+=ans[i]*A[i][j];assert(t==r);for(auto x:ans)cout<<" "<<x;}cout<<endl;}}

~~~~~~


<a id="item-d4e5cdf4715a"></a>

### astra_max_plane/ten_cutless_fan.py

~~~~~~py
"""Create exact integral necessary active-cone inequalities for the full S11 noncut period recursion.
Optional SciPy only suggests rows: all emitted inequalities remain mathematical truths checked by dot products."""
from eleven_mixed_min import parts,profile,Y
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from sympy import Matrix
from functools import cache
from math import gcd,lcm
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import numpy as np,sys,warnings,json
warnings.filterwarnings('ignore')
def matrix():
 B=[b for b in parts(9)if max(b)>1];A={b:profile(b)[1]for b in B};base=[(5,4),(4,4,1),(4,3,1,1),(3,3,3),(2,1,1,1,1,1,1,1)]
 x=np.array([A[b]for b in B]).T
 def weight(b):
  e=np.zeros(len(B));e[B.index(b)]=-1;v=linprog(e,A_eq=x,b_eq=Y,options=dict(threads=1)).fun;return -v
 order=sorted(set(B)-set(base),key=lambda b:(weight(b),b))+base
 return order,np.array([A[b]for b in order],dtype='int64')
def solve():
 order,A=matrix();m=len(A);F=[]
 @cache
 def det(ms):return round(np.linalg.det(np.array(ms,float)))
 for i in range(m-5+1):
  V=A[i:];co=V/V.sum(axis=1)[:,None];pts=np.delete(co,4,axis=1);ch=ConvexHull(pts);W=set()
  for ss in ch.simplices:
   p=V[ss];r=[]
   for j in range(5):
    B=np.delete(p,j,axis=1)
    # exact integer 4x4 determinant via balanced bareiss or sympy
    d=int(Matrix(B.tolist()).det(method='domain-ge'));r.append((-1)**j*d)
   t=np.array(r,dtype='int64');u=V@t
   if max(u)<=0:t=-t;u=-u
   if min(u)<0 or max(u)==0:continue
   z=gcd(*map(int,t));W.add(tuple(int(h)//z for h in t))
  # Even if hull suggests a subset only, extra search cannot suppress an actual solution.
  F.append(sorted(W));assert all(all(sum(x*y for x,y in zip(v,r))>=0 for v in V)for r in W)
 M=Matrix(A[-5:].T.tolist()).inv();ds=lcm(*(int(x.q)for x in M));inv=[[int(M[i,j]*ds)for j in range(5)]for i in range(5)]
 return dict(order=order,columns=A.tolist(),facets=F,den=ds,inv=inv,Y=Y)
if __name__=='__main__':
 o=solve();f=Path(__file__).parent/'certificate_examples/ten_cutless_fan.json';f.write_text(json.dumps(o,separators=(',',':'))+'\n')
 with open('/tmp/ten_cutless_fan.txt','w')as v:
  print(len(o['columns']),*o['Y'],file=v)
  for row in o['columns']:print(*row,file=v)
  for Q in o['facets']:
   print(len(Q),file=v)
   for q in Q:print(*q,file=v)
  print(o['den'],file=v)
  for row in o['inv']:print(*row,file=v)
 print('fan',len(o['columns']),list(map(len,o['facets'])),f.stat().st_size,flush=True)

~~~~~~


<a id="item-c1a1ae80af9f"></a>

### astra_max_plane/ten_cutless_first.py

~~~~~~py
from eleven_mixed_min import parts,profile,Y,K
import sys,json
from pathlib import Path
from functools import lru_cache
def solve(q):
 y=tuple(q*v for v in Y);B=[]
 for b in parts(9):
  if max(b)==1:continue
  z,p=profile(b)
  if all(c<=a for c,a in zip(p,y)):B.append((b,p))
 B.sort(key=lambda item:min(r//s for s,r in zip(item[1],y)if s))
 suf=[]
 from math import gcd
 for i in range(len(B)+1):suf.append(tuple(gcd(*(v[j]for b,v in B[i:])) if B[i:]else 0 for j in range(5)))
 count=0
 @lru_cache(None)
 def rec(i,r):
  nonlocal count;count+=1
  if max(r)==0:return ()
  if i==len(B):return None
  if any((v and s%v)or(v==0 and s>0)for s,v in zip(r,suf[i])):return None
  b,p=B[i];m=min(a//v for a,v in zip(r,p)if v)
  for x in range(m,-1,-1):
   s=rec(i+1,tuple(a-x*v for a,v in zip(r,p)))
   if s is not None:return ((b,x),)+s if x else s
  return None
 s=rec(0,y);print(q,'eligible',len(B),'exact nodes',count,'solution',s,flush=True)
 if s:
  f=Path(__file__).parent/'certificate_examples'/('cutless10_sym_full_q%d.json'%q);f.write_text(json.dumps(dict(n=10,k=q*K,m=7381*q,orbits=s),separators=(',',':'))+'\n')
 return s
if __name__=='__main__':
 for x in map(int,sys.argv[1:]):
  if solve(x):break

~~~~~~


<a id="item-67e30f974aff"></a>

### astra_max_plane/three_cut_frontier.py

~~~~~~py
"""Original 7-point exact double resource frontier, all k,m, no optimizer. Output 8 base witnesses and dense 6-period."""
from itertools import product
from collections import Counter
from tiny_truecuts import allgeom
from math import ceil
P=range(1,8);H=allgeom(3);cut={h for h in H if h.bit_count()==4};trip={h for h in H if h.bit_count()==3}
# Ordered masks use ordinary xyz, bit s for vertex s, bit0 never hit. Convert small masks to integral hyperplanes.
eq={}
for d in range(1,5):
 for a in product(range(-3,4),repeat=3):
  h=sum(1<<s for s in P if sum(a[i] for i in range(3)if s>>i&1)==d)
  if h and h not in eq:eq[h]=(d,a)
seeds={(2,4):[60,90,240,134],(2,5):[22,104,104,134,146],(3,6):[60,90,240,104,134,134],(3,7):[22,104,104,104,134,146,148],(4,8):[60,90,102,170,204,104,146,148],(4,9):[60,90,104,104,104,134,134,146,148],(6,11):[60,60,90,90,102,170,204,240,240,134,134],(7,13):[60,60,90,90,102,102,170,170,204,204,240,146,148]}
def audit():
 assert len(cut)==6 and len(trip)==5 and max(map(int.bit_count,(h for h in H if h not in cut)))==3
 base=dict(seeds)
 for (k,m),L in seeds.items():
  assert len(L)==m and all(h in H and h in eq for h in L) and min(sum(h>>s&1 for h in L)for s in P)>=k
  assert sum(h in cut for h in L)==7*k+(k%3!=0)-3*m
 for a,b in [(5,(2,3)),(6,(3,3)),(7,(4,3))]:
  A,B=b
  for (k,m),L in list(base.items()):
   for (j,n),F in list(base.items()):
    if (k,j)==(A,B):base[a,m+n]=L+F
 for a in range(2,8):
  L=(11*a+5)//6;U=(7*a+(a%3!=0))//3
  assert all((a,m)in base for m in range(L,U+1))
  for m in range(L,U+1):assert sum(h in cut for h in base[a,m])==7*a+(a%3!=0)-3*m
 assert all((6,m)in base for m in range(11,15))
 print('PASS all native 3D bases; exact resource for each k>=2 and EACH m>=ceil(11k/6)')
 for h in sorted({h for L in seeds.values()for h in L}):print(h,eq[h])
if __name__=='__main__':audit()

~~~~~~


<a id="item-b2ebffe26671"></a>

### astra_clifton4/eight_positive_normals.cpp

~~~~~~cpp
// Exact nonzero-absolute-value projective normal catalogue for 8D. No lookup, only Hadamard |a_i|<=32.
#include <bits/stdc++.h>
using namespace std;int w[9],dp[8][232],sx[128],inv[127];long long npre,ns,ranktests,full;ofstream out;
bool rk8(const vector<int>&A,const vector<int>&B){int p[8][8]{},r=0;for(int b=0;b<2;b++)for(int x:b?B:A){int v[8];x+=128*b;for(int k=0;k<8;k++)v[k]=x>>k&1;for(int i=0;i<8;i++)if(v[i]){
if(p[i][i]){int t=v[i];for(int j=i+1;j<8;j++)v[j]=(v[j]-t*p[i][j]%127+127)%127;v[i]=0;}else{int t=inv[v[i]];for(int j=i;j<8;j++)p[i][j]=t*v[j]%127;if(++r==8)return true;break;}}}return false;}
void last(int total,int g){npre++;bool init=false;vector<int> occ[225],empty;for(int p=w[6];p<=32;p++){w[7]=p;int gp=gcd(g,p);for(int q=p+((total+p-p)&1);q<=32;q+=2){int t=(total+p-q)/2;if(t<0)continue;ns++;if(gcd(gp,q)!=1||dp[7][t]+(t>=p?dp[7][t-p]:0)<8)continue;
 if(!init){for(int i=0;i<128;i++)occ[sx[i]].push_back(i);init=true;}ranktests++;if(!rk8(occ[t],t>=p?occ[t-p]:empty))continue;w[8]=q;full++;for(int i=0;i<9;i++)out<<w[i]<<(i==8?'\n':' ');}}}
void rec(int k,int lo,int t,int g){if(k==7){last(t,g);return;}for(int p=lo;p<=32;p++){w[k]=p;for(int i=0;i<=t+p;i++)dp[k+1][i]=(i<=t?dp[k][i]:0)+(i>=p?dp[k][i-p]:0);for(int x=0;x<(1<<k);x++)sx[x+(1<<k)]=sx[x]+p;rec(k+1,p,t+p,gcd(g,p));}}
int main(int ac,char**av){out.open(av[1]);dp[0][0]=1;for(int i=1;i<127;i++)for(int j=1;j<127;j++)if(i*j%127==1)inv[i]=j;rec(0,1,0,0);cerr<<"positive seven prefixes "<<npre<<" candidate last pairs "<<ns<<" rank tests "<<ranktests<<" full rank positive-abs normals "<<full<<'\n';}

~~~~~~


<a id="item-180c32a6995d"></a>

### astra_cube6/small/five_terminal_independent.py

~~~~~~py
"""Independent verification of five-cut terminal residues: enumerate degrees,
3-multiple pair-codegree boxes, triangle decompositions and direct pivot-star
pair graph reconstruction (no GF2/GF3 inversion as in C++)."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;H=np.fromfile(P/'nonedge.bin','<u8');V=[s for s in range(1,128) if s.bit_count()<=3];F=[s for s in range(1,128) if s.bit_count()==4];E=list(combinations(range(7),2));T=[tuple(i for i in range(7) if not f>>i&1) for f in F];P3=[[j for j,e in enumerate(E)if all(i in t for i in e)]for t in T];stats=Counter()
def comp(n,d):
 if d==1:yield(n,);return
 for x in range(n+1):
  for z in comp(n-x,d-1):yield(x,)+z
def neg(v,f):return -1 if (v&f).bit_count()%2 else 1
for line in (P/'e5-typed.in').open():
 u=list(map(int,line.split()));q,e,z=u[:3];lo=u[3:3+q];s4=[7+sum(sum(neg(v,f)for i,v in enumerate(V) if int(H[j])>>i&1)for j in lo)for f in F];s6=[0]*7
 for f,v in zip([s for s in range(1,128)if s.bit_count()==6],u[-7:]):s6[(127^f).bit_length()-1]=v
 f4=sum(s4)+24*(2*z-13+q);A,B,C=next((a,b,c)for a,b,c in comp(e,3)if -5*a-5*b+3*c==f4 and -5*a+3*b-c==sum(s6));h=B-A-C;r=[(ss+2*h-sum(s6[i]for i in t))//4 for ss,t in zip(s4,T)];R=[sum(v for v,t in zip(r,T) if all(k in t for k in ed)) for ed in E];bm=[(sum(v for v,t in zip(r,T) if i in t)-B)%3 for i in range(7)];kp=[(s-h)//2 for s in s6]
 def qcheck(a,bd,c,cd):
  stats['triple']+=1;pp=min(range(7),key=bd.__getitem__);oth=list(set(range(7))-{pp});pv=[E.index(tuple(sorted((pp,j)))) for j in oth];pair=set(range(21))-set(pv)
  for xs in comp(bd[pp],6):
   rem=bd.copy();bb=[0]*21
   for j,v in zip(pv,xs):
    bb[j]=v
    for i in E[j]:rem[i]-=v
   if min(rem)<0:continue
   for j in pair:
    i,k=E[j];t=T.index(tuple(sorted((pp,i,k))));b0=(r[t]+sum(cd[a]for a in P3[t])-2*c[t]-bb[E.index(tuple(sorted((pp,i))))]-bb[E.index(tuple(sorted((pp,k))))])%6;bb[j]=b0;rem[i]-=b0;rem[k]-=b0
   if min(rem)<0 or any(x%6 for x in rem):continue
   # Enumerate admissible extra multiples of 6 on nonpivot pairs.
   pp2=sorted(pair)
   def rest(t):
    if t==len(pp2):
     if any(rem):return
     m={1<<i:x for i,x in enumerate(a)};m.update({(1<<i)|(1<<j):v for(i,j),v in zip(E,bb)});m.update({sum(1<<i for i in tr):v for tr,v in zip(T,c)});wt=[sum(n*neg(v,f) for v,n in m.items())for f in F];dif=[x-y for x,y in zip(wt,s4)]
     if all(v%24==0 for v in dif) and sum(v//24 for v in dif)==2*z-(13-q) and sum(max(0,v//24)for v in dif)<=z:stats['solution']+=1
     return
    j=pp2[t];i,k=E[j]
    for v in range(0,min(rem[i],rem[k])+1,6):
     bb[j]+=v;rem[i]-=v;rem[k]-=v;rest(t+1);rem[i]+=v;rem[k]+=v;bb[j]-=v
   rest(0)
 def complete(a,bd,cd,lv,up):
  left=[2*x for x in cd];cm=lv.copy()
  for j,(i,h0) in enumerate(E):left[i]-=lv[j];left[h0]-=lv[j]
  if min(left)<0 or any(x%3 for x in left):return
  def trideg(y,c):
   if not any(y):qcheck(a,bd,c,cm);return
   j=max(range(21),key=y.__getitem__);ls=[t for t,ex in enumerate(P3)if j in ex and all(y[k] for k in ex)];n=y[j]
   if not ls:return
   for x in comp(n,len(ls)):
    yy=y.copy()
    for t,v in zip(ls,x):
     for k in P3[t]:yy[k]-=v
    if min(yy)<0:continue
    cc=c.copy()
    for t,v in zip(ls,x):cc[t]+=v
    trideg(yy,cc)
  def rec(j):
   if j==21:
    if not any(left):stats['codeg']+=1;trideg(cm.copy(),[0]*35)
    return
   i,k=E[j];m=min(up[j]-lv[j],left[i],left[k])
   for v in range(0,m+1,3):
    left[i]-=v;left[k]-=v;cm[j]=lv[j]+v;rec(j+1);left[i]+=v;left[k]+=v
  rec(0)
 slack=2*B-sum(bm)
 if slack<0 or slack%3:continue
 for bu in comp(slack//3,7):
  bd=[x+3*y for x,y in zip(bm,bu)]
  if max(bd)>B:continue
  for a in comp(A,7):
   cd=[n+k-x for n,k,x in zip(bd,kp,a)]
   if min(cd)<0 or max(cd)>C:continue
   bl=[];rt=[]
   for j,(i,k) in enumerate(E):
    u=(bd[i]+bd[k]-2*cd[i]-2*cd[k]-R[j])%3;m=max(0,cd[i]+cd[k]-C);M=min(cd[i],cd[k]);m+=(u-m)%3;M-=(M-u)%3
    if m>M:break
    bl.append(m);rt.append(M)
   if len(bl)<21:continue
   complete(a,bd,cd,bl,rt)
print(stats);assert stats['codeg']==5576 and stats['triple']==78 and not stats['solution'];print('PASS independent direct pair-star reconstruction and codegree/triangle enumeration')

~~~~~~
