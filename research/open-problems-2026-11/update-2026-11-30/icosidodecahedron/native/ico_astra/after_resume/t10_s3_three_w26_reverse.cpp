#include "t11_active_exact.hpp"
#include <array>
#include <vector>
#include <unordered_map>
#include <numeric>
#include <algorithm>
using namespace std;using U=uint64_t;
B P0[30],N0[30],rowhit[32];
array<B,10>D,Xbase;
B up[26],lo[26],A[3],F[3];int b;
struct Form{int g;B src;};
using S=array<B,10>;
struct W{array<B,10> f;vector<Form> circuit;};
vector<W> X;
unordered_map<U,B> Z;
long long branch=0,signed_states=0,pref=0,leaf=0;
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
B dom(B row,B d){
 U v=(U(row)<<32)|d;
 auto a=Z.find(v);if(a!=Z.end())return a->second;
 B s=row,t=0;
 while(t!=s){t=s;
  // Different order from primary and literal simultaneous side emptiness.
  B z=0;
  for(int j=29;j>=0;j--)if(!(d>>j&1)){
   if(!(s&P0[j]))z|=N0[j];if(!(s&N0[j]))z|=P0[j];
  }
  s&=~z;
 }
 if(!s||!ranktest(s,d))s=0;
 return Z[v]=s;
}
bool search(const W&w,int j,B used,array<B,3> mandatory,const S&R,vector<pair<B,int>> const&M){
 if(j==10){assert(!(mandatory[0]|mandatory[1]|mandatory[2]));++leaf;return true;}
 auto [g,c]=w.circuit[j];
 int end=0;for(int i=j;i<10&&w.circuit[i].g==g;i++)++end;
 B possible=A[g]&~used;
 if(__builtin_popcount(mandatory[g])>end||__builtin_popcount(possible)<end)return false;
 if(__builtin_popcount(mandatory[g])==end)possible&=mandatory[g];
 for(B u=possible;u;u&=u-1){
  ++branch;int k=__builtin_ctz(u);
  S S0=R;bool ok=true;
  for(B v=c;v;v&=v-1){int q=__builtin_ctz(v);S0[q]=dom(S0[q]&up[k],D[q]);if(!S0[q]){ok=false;break;}}
  if(!ok)continue;
  vector<pair<B,int>>C=M;C.emplace_back(c,k);
  for(auto [U,z]:C){
   B p=0;
   for(B w=U;w;w&=w-1)p|=S0[__builtin_ctz(w)];
   if((p&lo[z])!=lo[z]){ok=false;break;}
  }
  if(!ok)continue;
  ++pref;
  auto m0=mandatory;m0[g]&=~(1u<<k);
  if(search(w,j+1,used|(1u<<k),m0,S0,C))return true;
 }
 return false;
}
int main(){
 setup();
 for(int i=0;i<30;i++)for(int j=0;j<32;j++)if(AA[i][j]){
  rowhit[j]|=1u<<i;
  (AA[i][j]>0?P0[i]:N0[i])|=1u<<j;
 }
 int n;cin>>n;X.resize(n);
 for(auto &w:X){
  for(auto &f:w.f)cin>>f;
  for(int i=0;i<10;i++){
   B s;cin>>s;B t=0;for(B q=s;q;q&=q-1)t|=w.f[__builtin_ctz(q)];
   assert(__builtin_popcount(t)==2);
   int g=__builtin_ctz(7^t);w.circuit.push_back({g,s});
  }
  sort(w.circuit.begin(),w.circuit.end(),[](auto a,auto b){return (a.g+2)%3<(b.g+2)%3;});
  for(int i=0,x;i<15;i++)cin>>x;
 }
 int m;cin>>m;long long remain=0;
 for(int i=0;i<m;i++){
  int geom;B H[3];cin>>geom;for(B &x:H)cin>>x;cin>>b;
  for(int j=0;j<3;j++)cin>>A[j]>>F[j];
  for(B &r:up)cin>>r;for(B &r:lo)cin>>r;
  bool go=false;
  for(auto &w:X){
   ++signed_states;bool ok=true;
   for(int k=0;k<10;k++){
    D[k]=0;for(int j=0;j<3;j++)if(w.f[k]>>j&1)D[k]|=H[j];
    Xbase[k]=dom(~B(0),D[k]);
    if(!Xbase[k])ok=false;
   }
   if(!ok)continue;
   if(search(w,0,1u<<b,{F[0],F[1],F[2]},Xbase,{})){++remain;cout<<i<<"\n";break;}
  }
 }
 cerr<<"independent raw W26 actual tuples "<<m<<" unquotiented signed "<<signed_states<<" branch "<<branch<<" raw prefix "<<pref<<" short complete "<<leaf<<" remain "<<remain<<"\n";
 assert(remain==0);
}
