#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
#include <map>
#include <cassert>
using namespace std;using B=uint32_t;
vector<pair<int,int>> E0;
struct P{B d;vector<B> m[2];};
bool has(B u,const vector<B>&v){for(B w:v)if((u&w)==w)return true;return false;}
bool br(B m){
 for(B t=m;t;t&=t-1){
  int j=__builtin_ctz(t);auto [a0,b0]=E0[j];int r=1<<a0;
  for(int prev=0;prev!=r;){
   prev=r;for(B p=m^(1u<<j);p;p&=p-1){auto [a,b]=E0[__builtin_ctz(p)];int k=(1<<a)|(1<<b);if(r&k)r|=k;}
  }
  if((r>>b0&1)==0)return true;
 }
 return false;
}
int main(){
 int n,k;cin>>n>>k;vector<B>R(n);for(auto &r:R)cin>>r;
 for(int i=0,a,b;i<30;i++){cin>>a>>b;E0.emplace_back(a,b);}
 vector<P>P0(k);
 for(auto&t:P0){cin>>t.d;for(int a=0;a<2;a++){int l;cin>>l;t.m[a].resize(l);for(auto&v:t.m[a])cin>>v;}}
 int L;cin>>L;vector<array<long long,5>> C(k);
 for(int l=0;l<L;l++){
  B f;array<int,8>I;cin>>f;for(auto&i:I)cin>>i;
  array<B,6> G;
  G[0]=G[1]=~B(0);
  for(int j=0;j<4;j++){B a=R[I[2*j]],b=R[I[2*j+1]];G[0]&=a;G[1]&=b;G[j+2]=a&b;}
  for(int j=0;j<k;j++){
   auto &s=P0[j];if(f&s.d)continue;++C[j][0];
   int sign=-1;
   for(int c=0;c<2;c++){
    if(!has(G[0],s.m[c])||!has(G[1],s.m[c]))continue;
    if(!has(G[2],s.m[1-c])||!has(G[3],s.m[1-c])||!has(G[4],s.m[1-c])||!has(G[5],s.m[1-c]))continue;
    sign=c;break;
   }
   if(sign<0)continue;++C[j][1];
   bool b=br(f);C[j][2]+=!b;
   unsigned nodes=0;
   for(B w=f|s.d;w;w&=w-1){auto [a,b]=E0[__builtin_ctz(w)];nodes|=(1<<a)|(1<<b);}
   if(nodes!=63)continue;
   ++C[j][3];C[j][4]+=!b;
   cout<<s.d<<" "<<f<<" "<<b<<" "<<sign;
   for(int i:I)cout<<" "<<i;
   cout<<"\n";
  }
 }
 for(int j=0;j<k;j++){
  auto &s=P0[j];cerr<<"true gamma "<<s.d<<" raw";
  for(auto n:C[j])cerr<<" "<<n;
  cerr<<"\n";
 }
}
