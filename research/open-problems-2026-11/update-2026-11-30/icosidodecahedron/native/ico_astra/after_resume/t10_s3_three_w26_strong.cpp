#include "t11_active_exact.hpp"
#include <array>
#include <vector>
#include <set>
#include <map>
#include <unordered_map>
#include <numeric>
#include <algorithm>
using namespace std;using U=uint64_t;
using X=array<B,10>;
const B all=(1u<<26)-1;
B PP[30],NN[30],touch[32],demand[10];
struct Types{array<B,10> f; vector<B> shortg[3];array<B,15> longg;};
vector<Types>T;
struct GG{B c,lo,hi;};
unordered_map<U,B> cache;
B dom(B r,B d){
 if(!r)return 0;
 U q=(U(r)<<32)|d;
 auto it=cache.find(q);if(it!=cache.end())return it->second;
 B b=r,z,t=0;
 do{
  z=b;
  for(B u=ALL30^d;u;u&=u-1){int j=__builtin_ctz(u);if(!(b&PP[j]))b&=~NN[j];if(!(b&NN[j]))b&=~PP[j];}
 }while(z!=b);
 for(B u=b;u;u&=u-1)t|=touch[__builtin_ctz(u)];
 if((t&d)!=d||!active(b,d))b=0;
 if(cache.size()>3000000)cache.clear();
 return cache[q]=b;
}
B lo[26],hi[26],allowed[3],forced[3],param0[3];
long long seq=0,q0=0,q1=0,sh=0,ml=0,full=0;
int bslot;
bool literal(const X&X0,const vector<pair<B,int>>&J){
 for(auto [M,p]:J){
  B u=0;
  for(B v=M;v;v&=v-1)u|=X0[__builtin_ctz(v)];
  if((u&lo[p])!=lo[p])return false;
 }
 return true;
}
bool possible(B M,int p,const X&X0){
 B u=0;
 for(B v=M;v;v&=v-1){
  int k=__builtin_ctz(v);B b=dom(X0[k]&hi[p],demand[k]);if(!b)return false;u|=b;
 }
 return (u&lo[p])==lo[p];
}
bool match(const Types&V,B used,const X&X0){
 vector<int>dest;
 for(B u=all^used;u;u&=u-1)dest.push_back(__builtin_ctz(u));
 assert(dest.size()==15);
 vector<int>adj[15];int adjCount[15];
 for(int i=0;i<15;i++){
  for(int k=0;k<15;k++)if(possible(V.longg[i],dest[k],X0))adj[i].push_back(k);
  if(adj[i].empty())return false;
 }
 ++ml;
 int order[15];iota(order,order+15,0);sort(order,order+15,[&](int i,int j){return adj[i].size()<adj[j].size();});
 int rem[15];fill(rem,rem+15,-1);
 for(int i:order){
  B bb=0;
  auto go=[&](auto&&go,int i)->bool{
   for(int k:adj[i]){
    if(bb>>k&1)continue;
    bb|=1u<<k;
    if(rem[k]<0||go(go,rem[k])){rem[k]=i;return true;}
   }
   return false;
  };
  if(!go(go,i))return false;
 }
 return true;
}
bool add_group(int g,const Types&V,B used,const X&X0,const vector<pair<B,int>>&A){
 if(g==3){
  ++sh;
  return match(V,used,X0);
 }
 B a=allowed[g]&~used,f=forced[g];
 if(f&used||(f&a)!=f)return false;
 int n=V.shortg[g].size();
 if(__builtin_popcount(a)<n||__builtin_popcount(f)>n)return false;
 B free=a^f;
 for(B v=free;;v=(v-1)&free){
  if(__builtin_popcount(v|f)==n){
   vector<int>L;
   for(B r=v|f;r;r&=r-1)L.push_back(__builtin_ctz(r));
   do{
    ++seq;
    X Z=X0;
    auto J=A;bool go=true;
    for(int i=0;i<n;i++){
     B M=V.shortg[g][i];int j0=L[i];
     for(B u=M;u;u&=u-1){int j=__builtin_ctz(u);
      Z[j]=dom(Z[j]&hi[j0],demand[j]);
      if(!Z[j]){go=false;break;}
     }
     if(!go)break;
     J.emplace_back(M,j0);
    }
    if(!go||!literal(Z,J))continue;
    ++q0;
    if(add_group(g+1,V,used|v|f,Z,J))return true;
   }while(next_permutation(L.begin(),L.end()));
  }
  if(!v)break;
 }
 return false;
}
int main(int argc,char**argv){
 setup();
 for(int j=0;j<30;j++)for(int i=0;i<32;i++){
  auto x=AA[j][i];if(x){touch[i]|=1u<<j;(x>0?PP[j]:NN[j])|=1u<<i;}
 }
 int n;cin>>n;T.resize(n);
 for(auto &t:T){
  for(B &x:t.f)cin>>x;
  for(int j=0;j<10;j++){
   B z;cin>>z;int q=-1;
   for(int i=0;i<3;i++)if(!(t.f[__builtin_ctz(z)]>>i&1)){bool fine=true;for(B w=z;w;w&=w-1)if(t.f[__builtin_ctz(w)]>>i&1)fine=false;if(fine){assert(q==-1);q=i;}}
   assert(q>=0);t.shortg[q].push_back(z);
  }
  assert(t.shortg[0].size()==2&&t.shortg[1].size()==4&&t.shortg[2].size()==4);
  for(B&u:t.longg)cin>>u;
 }
 int m;cin>>m;long long cand=0,ex=0;
 int lim=argc>1?stoi(argv[1]):m;
 for(int d=0;d<m&&d<lim;d++){
  int geom;B F[3];cin>>geom;for(auto&r:F)cin>>r;cin>>bslot;
  for(int i=0;i<3;i++)cin>>allowed[i]>>forced[i];
  for(B&r:hi)cin>>r;for(B&r:lo)cin>>r;
  bool ok=false;int hit=-1;
  for(int i=0;i<n;i++){
   auto &t=T[i];++cand;
   for(int j=0;j<10;j++){demand[j]=0;for(int k=0;k<3;k++)if(t.f[j]>>k&1)demand[j]|=F[k];}
   X X0;for(int j=0;j<10;j++)X0[j]=dom(~B(0),demand[j]);
   if(any_of(X0.begin(),X0.end(),[](B x){return x==0;}))continue;
   if(add_group(0,t,1u<<bslot,X0,{})){ok=true;hit=i;break;}
  }
  if(ok){++ex;cout<<d<<" "<<hit<<"\n";}
  if(d%1000==0)cerr<<"actual physical cases "<<d<<"/"<<m<<" signed "<<cand<<" placements "<<seq<<" shorts "<<sh<<" left "<<ex<<" cache "<<cache.size()<<"\n";
 }
 cerr<<"actual full W26 required states "<<m<<" signed "<<cand<<" assigned groups "<<q0<<" all short "<<sh<<" long have all individual "<<ml<<" root left "<<ex<<" cache "<<cache.size()<<"\n";
}
