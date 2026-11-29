#include "t11_active_exact.hpp"
#include <array>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cstdio>
#include <tuple>
#include <climits>
#include <map>
#include <string>
#include <unordered_set>
using namespace std; using U=uint64_t;using State=array<B,10>;
B PP[30],NN[30],d[10],F[3],H0[16],Map[30],SR[30];
struct W{array<B,10>f;vector<B> c[3];vector<B> all;int nshort;};
unordered_map<U,B>C;
#ifdef EULER_REVERSE
bool ranktest(B r,B d){
 int u[32],n=0;for(B w=r;w;w&=w-1)u[n++]=__builtin_ctz(w);
 array<long long,32>L[32]={};int p[32],k=0;
 auto reduce=[&](array<long long,32>&a){
  for(int j=0;j<k;j++){
   int h=p[j];long long q=a[h];if(!q)continue;
   auto ss=L[j][h];std::array<__int128_t,32>t{};
   __int128_t gg=0;
   auto gcd128=[](__int128_t a,__int128_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){auto c=a%b;a=b;b=c;}return a;};
   for(int i=0;i<n;i++){t[i]=(__int128_t)ss*a[i]-(__int128_t)q*L[j][i];gg=gcd128(gg,t[i]);}
   if(!gg){a.fill(0);return -1;}
   assert(gg<=LLONG_MAX);
   for(int i=0;i<n;i++)a[i]=val(t[i],(long long)gg);
  }
  for(int i=0;i<n;i++)if(a[i])return i;
  return -1;
 };
 for(int j=0;j<30;j++)if(!(d>>j&1)){
  array<long long,32>a{};
  for(int i=0;i<n;i++)a[i]=AA[j][u[i]];
  int q=reduce(a);
  if(q>=0){p[k]=q;L[k++]=a;}
 }
 for(int j=0;j<30;j++)if(d>>j&1){
  array<long long,32>a{};
  for(int i=0;i<n;i++)a[i]=AA[j][u[i]];
  if(reduce(a)<0)return false;
 }
 return true;
}
B dom(B b,B q){
 U v=(U(b)<<32)|q; auto it=C.find(v); if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;B z=0;for(int j=29;j>=0;--j)if(!(q>>j&1)){if(!(b&PP[j]))z|=NN[j];if(!(b&NN[j]))z|=PP[j];}b&=~z;}
 if(b&&!ranktest(b,q))b=0;
 if(C.size()>2000000)C.clear();return C[v]=b;
}
#else
B dom(B b,B q){
 U v=(U(b)<<32)|q;auto it=C.find(v);if(it!=C.end())return it->second;
 B t=0;while(t!=b){t=b;for(B z=ALL30^q;z;z&=z-1){int j=__builtin_ctz(z);if(!(b&PP[j]))b&=~NN[j];if(!(b&NN[j]))b&=~PP[j];}}
 if(!b||!active(b,q))b=0;
 if(C.size()>2000000)C.clear();return C[v]=b;
}
#endif
struct Mark{ B hi,lo;int label; }; 
struct Pattern{vector<Mark> g;};
struct CF{B f,nd;int s;vector<Pattern> v[6];int ix;};
struct X{int T[3];vector<W> v;};vector<X>T;
struct AA0{array<int,32> lab;array<B,32> low;State r;B use;};
struct Finish{B P,D;int m;};
int n0,N,nsh,b0;B single;
long long fcount=0,tried=0,cur=0,pc=0,full=0,st0=0,fbad=0,can=0;
vector<B>outside;unordered_map<U,int> finishcache;
int finish_need(B P,B D){
 U u=(U(P)<<32)|D;auto it=finishcache.find(u);if(it!=finishcache.end())return it->second;
 int ret=30;
 for(B v=(single^P);;v=(v-1)&(single^P)){
  int use=__builtin_popcount(v); if(use<ret)ret=min(ret,use+__builtin_popcount(outside[v|P]&~D));
  if(!v)break;
 }
 if(finishcache.size()>600000)finishcache.clear();return finishcache[u]=ret;
}
B high(int f){return f<nsh?H0[f]:SR[f-nsh];}
long long candstats[3]={};
void permute_0(const W&w,const vector<B>&shorts,int i,const vector<Mark>&g,B used,const AA0&O,vector<AA0>&out){
 if(i==(int)g.size()){out.push_back(O);return;}
 auto &z=g[i];
 for(int p=0;p<(int)shorts.size();p++)if(!(used>>p&1)){
  B a=shorts[p];auto it=find(w.all.begin(),w.all.end(),a);assert(it!=w.all.end());int k=it-w.all.begin();
  AA0 q=O;B rr=0; bool ok=true;
  for(B v=a;v;v&=v-1){int j=__builtin_ctz(v);q.r[j]=dom(q.r[j]&z.hi,d[j]);if(!q.r[j]){ok=false;break;}rr|=q.r[j];}
  if(!ok||(rr&z.lo)!=z.lo)continue;
  bool go=true;
  for(B t=q.use;t;t&=t-1){int v=__builtin_ctz(t); B b=0;for(B a=w.all[v];a;a&=a-1)b|=q.r[__builtin_ctz(a)];if((b&q.low[v])!=q.low[v]){go=false;break;}}
  if(!go)continue;
  q.lab[k]=z.label;q.low[k]=z.lo;q.use|=1u<<k;
  permute_0(w,shorts,i+1,g,used|(1u<<p),q,out);
 }
}
bool add(const W&w,const AA0&A,const AA0&B0,AA0&C0){
 for(B v=A.use&B0.use;v;v&=v-1){int i=__builtin_ctz(v);if(A.lab[i]!=B0.lab[i])return false;}
 C0=A;
 for(int i=0;i<10;i++)if(!(C0.r[i]=dom(A.r[i]&B0.r[i],d[i])))return false;
 C0.use|=B0.use;
 for(B v=B0.use;v;v&=v-1){int i=__builtin_ctz(v);C0.lab[i]=B0.lab[i];C0.low[i]|=B0.low[i];}
 for(B v=C0.use;v;v&=v-1){int i=__builtin_ctz(v);B r=0;for(B z=w.all[i];z;z&=z-1)r|=C0.r[__builtin_ctz(z)];if((r&C0.low[i])!=C0.low[i])return false;}
 return true;
}
Finish current(const AA0&q){
 int m=__builtin_popcount(q.use);B P=1u<<b0,D=0;
 for(B v=q.use;v;v&=v-1){int j=q.lab[__builtin_ctz(v)];if(j<nsh)P|=1u<<j;else D|=1u<<(j-nsh);}
 return {P,D,m};
}
bool canfinish(const AA0&q){auto p=current(q);return finish_need(p.P,p.D)<=N-p.m;}
long long compatible=0,fullchecks=0,passes_cover=0,geos=0,nodes=0,mpass=0,jpass=0;
bool full_cover(const W&w,const AA0&q){
 ++fullchecks;
 B rb=1u<<b0;
 for(int j=0;j<30;j++){
  State R;B canSlots=0;
  for(int i=0;i<10;i++){
   R[i]=(d[i]>>j&1)?0:dom(q.r[i]&SR[j],d[i]);
   if(R[i])canSlots|=1u<<i;
  }
  B s=0;bool any=false;
  for(int z=0;z<N;z++){
   if((w.all[z]&canSlots)!=w.all[z])continue;
   if(q.use>>z&1){int k=q.lab[z];if(k<nsh?!(Map[j]>>k&1):j!=k-nsh)continue;}
   any=true;s|=w.all[z];
  }
  if(!any)return false;
  B cap=(Map[j]&rb)?H0[b0]:0;
  for(B v=s;v;v&=v-1)cap|=R[__builtin_ctz(v)];
  if((cap&SR[j])!=SR[j])return false;
 }
 ++passes_cover;return true;
}
bool place(const W&w,const AA0&q,int k,const Mark&mark,AA0&z){
 z=q;B r=0;
 for(B v=w.all[k];v;v&=v-1){int j=__builtin_ctz(v);z.r[j]=dom(z.r[j]&mark.hi,d[j]);if(!z.r[j])return false;r|=z.r[j];}
 if((r&mark.lo)!=mark.lo)return false;
 for(B t=q.use;t;t&=t-1){int i=__builtin_ctz(t);B b=0;for(B v=w.all[i];v;v&=v-1)b|=z.r[__builtin_ctz(v)];if((b&q.low[i])!=q.low[i])return false;}
 z.use|=1u<<k;z.lab[k]=mark.label;z.low[k]=mark.lo;return true;
}
bool matching(const vector<B>&A){
 int v[32];fill(v,v+32,-1);
 for(int x=0;x<(int)A.size();x++){
  B on=0;
  auto dfs=[&](auto&&dfs,int x)->bool{
   for(B s=A[x];s;s&=s-1){int j=__builtin_ctz(s);if(on>>j&1)continue;on|=1u<<j;if(v[j]<0||dfs(dfs,v[j])){v[j]=x;return true;}}
   return false;
  };
  if(!dfs(dfs,x))return false;
 }
 return true;
}
bool remainder(const W&w,const AA0&q,vector<Mark>&G,int mode=0){
 ++nodes;
 if(G.empty())return full_cover(w,q);
 B unassigned=((1u<<N)-1)^q.use;vector<B> col(G.size(),0);AA0 next;
 int k=-1;
 for(int j=0;j<(int)G.size();j++){
  for(B v=unassigned;v;v&=v-1){int i=__builtin_ctz(v);if(place(w,q,i,G[j],next))col[j]|=1u<<i;}
  if(!col[j])return false;
  if(k<0||__builtin_popcount(col[j])<__builtin_popcount(col[k]))k=j;
 }
 if(!matching(col))return false;
 if(!mode){++mpass;return true;}
 auto m=G[k];swap(G[k],G.back());G.pop_back();bool ok=false;
 for(B v=col[k];v;v&=v-1){int i=__builtin_ctz(v);bool b=place(w,q,i,m,next);assert(b);if(remainder(w,next,G,mode)){ok=true;break;}}
 G.push_back(m);swap(G[k],G.back());return ok;
}
int fullmode;
bool complete(const W&w,const AA0&q){
 ++compatible;
 if(!full_cover(w,q))return false;
 if(fullmode<0)return true;
 Finish f=current(q);B P=f.P,D=f.D;int R=N-f.m;
 for(B a=single^P;;a=(a-1)&(single^P)){
  B J=P|a,need=outside[J]&~D;int d=R-__builtin_popcount(a)-__builtin_popcount(need);
  if(d>=0){
   ++geos;vector<Mark> G;
   for(B b=a;b;b&=b-1){int j=__builtin_ctz(b);G.push_back({H0[j],H0[j],j});}
   for(B b=need;b;b&=b-1){int j=__builtin_ctz(b);B lo=0;
    if(!d){lo=SR[j];for(B s=Map[j]&J;s;s&=s-1)lo&=~H0[__builtin_ctz(s)];}
    G.push_back({SR[j],lo,nsh+j});
   }
   if(remainder(w,q,G,fullmode)){++jpass;return true;}
  }
  if(!a)break;
 }
 return false;
}
bool solve(const W&w,const AA0&base,vector<AA0>D[3]){
 int ix[3]={0,1,2};sort(ix,ix+3,[&](int a,int b){return D[a].size()<D[b].size();});
 #ifdef EULER_REVERSE
 swap(ix[0],ix[2]);
 #endif
 for(auto&a:D[ix[0]])if(canfinish(a))for(auto&b:D[ix[1]]){
  AA0 c,e;++pc;if(!add(w,a,b,c)||!canfinish(c))continue;
  for(auto&u:D[ix[2]]){++full;if(add(w,c,u,e)&&canfinish(e)&&complete(w,e)){++can;return true;}}
 }
 return false;
}
void catalog(CF&F,B rb){
 for(int T=0;T<6;T++)F.v[T].clear();
 B avail=0;for(B f=F.f;f;f&=f-1)avail|=Map[__builtin_ctz(f)];
 avail&=~rb;
 for(B p=avail;;p=(p-1)&avail){
  B no=(outside[p|rb]&F.f);int nseen=__builtin_popcount(p)+__builtin_popcount(no);
  for(int T=nseen;T<6;T++){
   if(F.s>T&&!(F.s==5&&T==4))continue;
   if(F.s==5&&T==4){int bc=0;for(B v=F.f;v;v&=v-1)bc+=!!(Map[__builtin_ctz(v)]&rb);if(bc<3)continue;}
   for(B relax=no;;relax=(relax-1)&no){
    if(__builtin_popcount(relax)<=T-nseen){
     Pattern Q;
     for(B q=p;q;q&=q-1){int j=__builtin_ctz(q);Q.g.push_back({H0[j],H0[j],j});}
     for(B q=no;q;q&=q-1){int j=__builtin_ctz(q);B lo=SR[j];for(B v=(p|rb)&Map[j];v;v&=v-1)lo&=~H0[__builtin_ctz(v)];
      if(relax>>j&1)lo=0;Q.g.push_back({SR[j],lo,nsh+j});
     }
     #ifdef EULER_REVERSE
     reverse(Q.g.begin(),Q.g.end());
     #endif
     F.v[T].emplace_back(move(Q));
    }
    if(!relax)break;
   }
  }
  if(!p)break;
 }
}
int main(int argc,char**argv){
 setup();for(int j=0;j<30;j++)for(int k=0;k<32;k++)if(AA[j][k])(AA[j][k]>0?PP[j]:NN[j])|=1u<<k;
 int nr,nf;cin>>n0>>N>>nsh>>nr;vector<int>roots(nr);for(int&x:roots)cin>>x;cin>>nf;single=(1u<<nsh)-1;
 vector<CF>phys(nf);
 for(int i=0;i<nf;i++){
  B p,nd=0;cin>>p;
  for(B q=p;q;q&=q-1){auto[a,b]=K6[__builtin_ctz(q)];nd|=1u<<a|1u<<b;}phys[i]={p,nd,__builtin_popcount(p),{},i};
 }
 for(int j=0;j<nsh;j++)cin>>H0[j];for(B&u:Map)cin>>u;for(B&u:SR)cin>>u;
 outside.resize(1u<<nsh);
 for(B z=0;z<=single;z++){
  B pref=0;for(int j=0;j<30;j++)if(__builtin_popcount(Map[j])!=2||(Map[j]&z)!=Map[j])pref|=1u<<j;outside[z]=pref;
 }
 vector<vector<vector<B>>>gp(nr);
 for(auto&g:gp){int n;cin>>n;g.resize(n,vector<B>(nf));for(auto&x:g)for(B&u:x)cin>>u;}
 int nx;cin>>nx;T.resize(nx);
 for(auto&g:T){
  for(int&t:g.T)cin>>t;int s;cin>>s;g.v.resize(s);
  for(auto&w:g.v){
   for(B&f:w.f)cin>>f;int m;cin>>m;
   w.all.resize(m);w.nshort=m;for(B&s:w.all){cin>>s;B q=0;for(B v=s;v;v&=v-1)q|=w.f[__builtin_ctz(v)];
    for(int j=0;j<3;j++)if(!(q>>j&1))w.c[j].push_back(s);
   }
   assert(m<16);for(int i=0;i<3;i++)assert((int)w.c[i].size()==g.T[i]);
   int k0;cin>>k0;assert(m+k0==N);w.all.resize(m+k0);for(int j=m;j<m+k0;j++)cin>>w.all[j];
  }
 }
 assert(cin);fullmode=argc>1?stoi(argv[1]):0;int rootlim=argc>2?stoi(argv[2]):nr;
 for(int rr=0;rr<rootlim;rr++){
  b0=roots[rr];finishcache.clear();B rb=1u<<b0;
  for(auto&g:phys)catalog(g,rb);
  for(int k=0;k<nx;k++){
   auto&q=T[k];vector<int>G[3];
   for(int z=0;z<3;z++)for(int i=0;i<nf;i++)if(!phys[i].v[q.T[z]].empty())G[z].push_back(i);
   for(int a:G[0])for(int b:G[1])if(!(phys[a].f&phys[b].f))for(int c:G[2]){
    int X0[3]={a,b,c};const CF &u=phys[a],&v=phys[b],&z=phys[c];
    if((q.T[0]==q.T[1]&&a>=b)||(q.T[1]==q.T[2]&&b>=c)||(u.f|v.f)&z.f||(u.nd|v.nd|z.nd)!=63||u.s+v.s+z.s<11)continue;
    array<B,3>Tgt={u.f,v.f,z.f};bool orbit=true;
    for(auto&g:gp[rr]){
     array<B,3>S={g[a],g[b],g[c]};
     if(q.T[0]==q.T[2])sort(S.begin(),S.end());else if(q.T[0]==q.T[1]){if(S[0]>S[1])swap(S[0],S[1]);}else if(q.T[1]==q.T[2]){if(S[1]>S[2])swap(S[1],S[2]);}
     if(S<Tgt){orbit=false;break;}
    }
    if(!orbit)continue;
    ++fcount;F[0]=u.f;F[1]=v.f;F[2]=z.f;
    struct Storage{vector<AA0> Y[3];};
    map<vector<B>,Storage> hist;
    for(int p=0;p<(int)q.v.size();p++){
     auto&w=q.v[p];++tried;AA0 start{};bool ok=true;
     for(int j=0;j<10;j++){
      d[j]=0;for(int i=0;i<3;i++)if(w.f[j]>>i&1)d[j]|=F[i];
      if(!(start.r[j]=dom(~B(0),d[j]))){ok=false;break;}
     }
     if(!ok)continue;
     ++st0;
     vector<B> key(w.f.begin(),w.f.end());key.push_back(0);key.insert(key.end(),w.all.begin(),w.all.begin()+w.nshort);
     auto [it,unique]=hist.try_emplace(key);auto&Y=it->second.Y;
     if(unique){
      int ord[3]={0,1,2};sort(ord,ord+3,[&](int i,int j){return phys[X0[i]].s>phys[X0[j]].s;});
      for(int i:ord){
       ++candstats[i];
       for(auto&L:phys[X0[i]].v[q.T[i]])permute_0(w,w.c[i],0,L.g,0,start,Y[i]);
       if(Y[i].empty())break;
      }
     }
     for(int i=0;i<3;i++)if(Y[i].empty())ok=false;
     if(!ok)continue;++cur;
     if(solve(w,start,Y))cout<<rr<<" "<<k<<" "<<F[0]<<" "<<F[1]<<" "<<F[2]<<" "<<p<<"\n";
    }
   }
   cerr<<"LOCAL W"<<n0<<" N"<<N<<" root "<<rr<<" group "<<k<<"/"<<nx<<" F "<<fcount<<" signed "<<tried<<" liveRaw "<<st0<<" all3 "<<cur<<" joins "<<pc<<" "<<full<<" left "<<can<<"\n";
  }
 }
 cerr<<"FINISH W"<<n0<<" N"<<N<<" F "<<fcount<<" signed "<<tried<<" liveRaw "<<st0<<" all3 "<<cur<<" joins "<<pc<<" "<<full<<" survivors "<<can<<" beforeFull "<<compatible<<" fullCover "<<passes_cover<<"/"<<fullchecks<<" global support geos "<<geos<<" remainders "<<nodes<<" independent "<<mpass<<" joined "<<jpass<<"\n";
}
