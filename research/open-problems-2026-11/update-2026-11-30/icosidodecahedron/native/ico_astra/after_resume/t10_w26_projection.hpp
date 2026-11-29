#pragma once
#include <array>
#include <unordered_map>
#include <vector>
#include <numeric>
#include <cstdint>
#include <algorithm>
using P5=std::array<long long,5>;
struct SB{int n=0;std::array<P5,5>b{};int piv[5]{};};
P5 clean(P5 v){
 long long g=0;
 for(auto x:v)g=std::gcd(g,x);
 if(g)for(auto &x:v)x/=g;
 for(auto x:v)if(x){if(x<0)for(auto &y:v)y=-y;break;}
 return v;
}
int elim(P5 &v,const SB&Z){
 for(int i=0;i<Z.n;i++){
  int p=Z.piv[i];if(!v[p])continue;
  auto a=Z.b[i][p],b=v[p];std::array<__int128_t,5>u{};
  for(int j=0;j<5;j++)u[j]=(__int128_t)a*v[j]-(__int128_t)b*Z.b[i][j];
  auto gcd128=[](__int128_t a,__int128_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){auto c=a%b;a=b;b=c;}return a;};
  __int128_t g=0;for(auto x:u)g=gcd128(g,x);if(!g)g=1;
  for(int j=0;j<5;j++){auto q=u[j]/g;assert(q>=LLONG_MIN&&q<=LLONG_MAX);v[j]=(long long)q;}
 }
 for(int j=0;j<5;j++)if(v[j])return j;
 return -1;
}
void append(P5 v,SB &A){
 int k=elim(v,A);if(k<0)return;
 assert(A.n<5);A.b[A.n]=clean(v);A.piv[A.n++]=k;
}
struct PK{B r,d,f;bool operator==(const PK&x)const{return r==x.r&&d==x.d&&f==x.f;}};
struct PH{size_t operator()(PK a)const{return (std::uint64_t(a.r)*0x6af31c521be93177ULL^std::uint64_t(a.d)*0x9e3779b97f4a7c15ULL)^a.f;}};
std::unordered_map<PK,SB,PH> pcache;
SB projection(B R,B D,B F){
 auto x=pcache.find({R,D,F});
 if(x!=pcache.end())return x->second;
 assert(!(D&F));int nd=__builtin_popcount(D),nf=__builtin_popcount(F);
 assert(nf>0&&nf<=5&&nd+nf<=30);
 int idx[32],n=0;for(B u=R;u;u&=u-1)idx[n++]=__builtin_ctz(u);
 long long M[30][32];int dn=0;
 for(B U=D;U;U&=U-1){
  int t=__builtin_ctz(U);
  for(int j=0;j<n;j++)M[dn][j]=AA[t][idx[j]];++dn;
 }
 for(B U=F;U;U&=U-1){
  int i=__builtin_ctz(U);for(int j=0;j<n;j++)M[dn][j]=AA[i][idx[j]];++dn;
 }
 long long prev=1;int r=0;
 for(int k=0;k<n&&r<nd;k++){
  int p=r;while(p<nd&&!M[p][k])p++;if(p==nd)continue;
  if(p!=r)for(int j=k;j<n;j++)std::swap(M[p][j],M[r][j]);
  long long q=M[r][k];
  for(int i=r+1;i<dn;i++){
   auto w=M[i][k];for(int j=k+1;j<n;j++)M[i][j]=val((__int128_t)q*M[i][j]-(__int128_t)w*M[r][j],prev);
   M[i][k]=0;
  }
  prev=q;++r;
 }
 SB V;
 for(int j=0;j<n;j++){P5 h{};for(int i=0;i<nf;i++)h[i]=M[nd+i][j];append(h,V);}
 if(pcache.size()>1000000)pcache.clear();
 return pcache[{R,D,F}]=V;
}
std::vector<P5> annihilate(const SB &Z,int n){
 std::vector<P5>C;
 for(int r=0;r<n;r++){
  bool y=false;for(int k=0;k<Z.n;k++)if(Z.piv[k]==r)y=true;if(y)continue;
  P5 q{};q[r]=1;
  for(int j=Z.n-1;j>=0;j--){
   int p=Z.piv[j];long long m=Z.b[j][p];assert(m);
   __int128_t ans=0;for(int k=0;k<n;k++)if(p!=k)ans-=(__int128_t)q[k]*Z.b[j][k];
   assert(ans>=LLONG_MIN&&ans<=LLONG_MAX);
   for(int k=0;k<n;k++)if(k!=p)q[k]=val((__int128_t)q[k]*m,1);
   q[p]=(long long)ans;q=clean(q);
  }
  C.push_back(q);
 }
 return C;
}
bool same_line(B F,B slots,const std::array<B,10>&R,const std::array<B,10>&D){
 int n=__builtin_popcount(F);SB equations;
 for(B u=slots;u;u&=u-1){
  int j=__builtin_ctz(u);
  if(D[j]&F)return false;
  auto Z=projection(R[j],D[j],F);
  if(!Z.n)return false;
  if(Z.n==n)continue;
  for(auto v:annihilate(Z,n))append(v,equations);
  if(equations.n==n)return false;
 }
 for(int i=0;i<n;i++){
  P5 y{};y[i]=1;
  if(elim(y,equations)<0)return false;
 }
 return true;
}
