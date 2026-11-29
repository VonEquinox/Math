#include "t11_active_exact.hpp"
#include "t10_w26_projection.hpp"
#include <array>
#include <unordered_map>
#include <map>
#include <vector>
#include <algorithm>
#include <set>
using namespace std;using U=uint64_t;
struct M{B r,d;bool positive;int j;};
struct Chart{vector<int>a,t;};
vector<Chart> charts;
using X=array<B,10>;
B T0[32];
long long checks0=0,checks1=0,two=0,extras=0,next0=0,alive=0;
unordered_map<U,bool> cache;
bool capable(B r,B d){U z=(U(r)<<32)|d;auto x=cache.find(z);if(x!=cache.end())return x->second;return cache[z]=any_active(r,ALL30^d);}
B touch(B m){B z=0;for(;m;m&=m-1)z|=T0[__builtin_ctz(m)];return z;}
bool proper(B r,B d,B n){
 if((d&n)||((touch(r)&n)!=n))return false;
 return capable(r,d);
}
B mb(B m, array<int,5> const &p){B z=0;for(;m;m&=m-1)z|=1u<<p[__builtin_ctz(m)];return z;}
vector<int> v(B m){vector<int>o;for(;m;m&=m-1)o.push_back(__builtin_ctz(m));return o;}
bool cover(const vector<pair<B,B>>&signed_known,const X &R){
 for(auto [sub,q]:signed_known){
  B p=0;for(;sub;sub&=sub-1)p|=R[__builtin_ctz(sub)];
  if((p&q)!=q)return false;
 }
 return true;
}
void put(const M&m,B x,X&R,X&D){
 for(;x;x&=x-1){
  int j=__builtin_ctz(x);R[j]&=m.r;D[j]|=m.d;
 }
}
bool add_extra(int id,const vector<M> &C,vector<pair<B,B>>const&K,const X&R,const X&D,const X&req,const X&ax,B common,B a,B b,B free,B cycle,B fA,B fB,vector<pair<B,int>> G){
 int j=G.size();
 if(j==int(C.size())){
  if(!same_line(fA,b|free,R,D)||!same_line(fB,a|free,R,D))return false;
  ++alive;cout<<id<<" "<<common;
  for(auto [u,j]:G)cout<<" "<<u;
  for(int j=0;j<10;j++)cout<<" "<<R[j]<<" "<<D[j];
  cout<<"\n";return true;
 }
 const M&m=C[j];bool k=cycle>>m.j&1;
 for(B u=1;u<1024;u++){
  if(__builtin_popcount(u)!=3)continue;
  if(k){
   if((u&common)||__builtin_popcount(u&a)>1||__builtin_popcount(u&b)>1||!(u&free))continue;
  }else if(u&(a|b))continue;
  bool q=true;
  for(B t=u;t;t&=t-1){int z=__builtin_ctz(t);if(__builtin_popcount(u&ax[z])!=1){q=false;break;}}
  if(!q)continue;
  for(auto [v,h]:G)if(v==u||(__builtin_popcount(u&v)>1&&((cycle>>h&1)!=k)))q=false;
  if(!q)continue;
  X R0=R,D0=D;put(m,u,R0,D0);
  for(auto [v,h]:G)if(__builtin_popcount(u&v)>1){
   for(B x=u|v;x;x&=x-1)D0[__builtin_ctz(x)]|=(1u<<h)|(1u<<m.j);
  }
  for(int i=0;i<10;i++)if(!proper(R0[i],D0[i],req[i])){q=false;break;}
  if(!q||!cover(K,R0))continue;
  ++next0;
  auto S=G;S.emplace_back(u,m.j);
  if(add_extra(id,C,K,R0,D0,req,ax,common,a,b,free,cycle,fA,fB,S))return true;
 }
 return false;
}
long long trial=0;
bool joint(int id,vector<M> A,vector<M> B0,vector<M> C,B nonfail,B am,B bm,B cycle,B rawFail){
 for(auto &f:charts)if(f.t.size()==A.size())for(auto &g:charts)if(g.t.size()==B0.size())
 for(B p:f.a)for(B q:g.a){
  int h=__builtin_popcount(p);if(h!=__builtin_popcount(q)||h>3)continue;
  array<int,5> pp;int p0=5,p1=0;
  auto Q=v(p);
  for(int j=0;j<5;j++){
   if(q>>j&1)pp[j]=Q[p1++];
   else pp[j]=p0++;
  }
  B amask=31^p,bmask=((1u<<p0)-1)^31,free=1023^((1u<<p0)-1);
  assert(__builtin_popcount(free)==h);
  array<B,10> ax={};
  for(B t:f.a)for(B u=t;u;u&=u-1)ax[__builtin_ctz(u)]=t;
  for(B t:g.a){B m=mb(t,pp);for(B u=m;u;u&=u-1)ax[__builtin_ctz(u)]=m;}
  for(B u=free;u;u&=u-1){int i=__builtin_ctz(u);ax[i]=1u<<i;}
  vector<int>S=f.t,T;for(B t:g.t)T.push_back(mb(t,pp));sort(T.begin(),T.end());
  do{do{
   ++trial;
   X R,D,req;R.fill(~B(0));
   for(int j=0;j<10;j++){
    B z=1u<<j;
    D[j]=nonfail| ((z&(amask|p))?am:0) | ((z&(bmask|p))?bm:0);
    req[j]=((z&p)?cycle:0) | ((z&(amask|free))?bm:0) | ((z&(bmask|free))?am:0);
    // The one noncycle small row, if not merged into either true big
    // plane, annihilates the shared axis and excludes A/B-exclusive slots.
    for(auto &m:C)if(!(cycle>>m.j&1)){
     if(z&p)D[j]|=1u<<m.j;
     if(z&(amask|bmask))req[j]|=1u<<m.j;
    }
   }
   vector<pair<B,B>>known;
   for(int j=0;j<int(A.size());j++){put(A[j],S[j],R,D);if(A[j].positive)known.emplace_back(S[j],A[j].r);}
   for(int j=0;j<int(B0.size());j++){put(B0[j],T[j],R,D);if(B0[j].positive)known.emplace_back(T[j],B0[j].r);}
   bool yes=cover(known,R);
   if(yes)++checks0;
   for(int j=0;j<10&&yes;j++)yes=proper(R[j],D[j],req[j]);
   if(!yes)continue;
   ++checks1;
   if(!same_line(am,bmask|free,R,D)||!same_line(bm,amask|free,R,D))continue;
   if(add_extra(id,C,known,R,D,req,ax,p,amask,bmask,free,cycle,am,bm,{}))return true;
  }while(next_permutation(T.begin(),T.end()));}while(next_permutation(S.begin(),S.end()));
 }
 return false;
}
int main(int argc,char**argv){
 setup();
 for(int i=0;i<32;i++)for(int j=0;j<30;j++)if(AA[j][i])T0[i]|=1u<<j;
 int t;cin>>t;charts.resize(t);
 for(auto &f:charts){int m,n;cin>>m>>n;f.a.resize(m);f.t.resize(n);for(int&i:f.a)cin>>i;for(int&i:f.t)cin>>i;}
 int n;cin>>n;
 int lim=argc>1?stoi(argv[1]):n;
 for(int id=0;id<n&&id<lim;id++){
  B fail,am,bm,ex;int a,b,c;cin>>fail>>am>>bm>>ex>>a>>b>>c;
  B nonfail=ALL30^fail;
  vector<M>A(a),B0(b),C(c);int i=-1;
  for(auto*m:{&A,&B0,&C})for(auto &v:*m){int z;cin>>v.r>>v.d>>z>>v.j;v.positive=z;}
  B cy=0;
  for(B t=ex;t;t&=t-1){int j=__builtin_ctz(t);auto [a0,b0]=K6[j];if(reach(ex^(1u<<j),a0)>>b0&1)cy|=1u<<j;}
  assert(__builtin_popcount(cy)>=2&&__builtin_popcount(ex^cy)<=1);
  if(joint(id,A,B0,C,nonfail,am,bm,cy,fail))continue;
  for(int j=0;j<int(C.size());j++)if(!(cy>>C[j].j&1)){
   auto L=A,R=B0,CC=C;CC.erase(CC.begin()+j);
   L.push_back(C[j]);joint(id,L,B0,CC,nonfail,am|(1u<<C[j].j),bm,cy,fail);
   R.push_back(C[j]);joint(id,A,R,CC,nonfail,am,bm|(1u<<C[j].j),cy,fail);
  }
  if(id%100==0)cerr<<id<<" physical trial "<<trial<<" real OR "<<checks0<<" nonzero directions "<<checks1<<" extra steps "<<next0<<" alive "<<alive<<"\n";
 }
 cerr<<"plane join actual "<<n<<" trial "<<trial<<" real OR "<<checks0<<" nonzero directions "<<checks1<<" extra steps "<<next0<<" alive "<<alive<<"\n";
}
