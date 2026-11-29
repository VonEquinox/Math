#include <array>
#include <algorithm>
#include <iostream>
#include <map>
#include <vector>
#include <cstdint>
#include <cassert>
using namespace std;
using B=uint32_t;using Count=uint64_t;using C=array<B,4>;
vector<C> rows;vector<B> raw;vector<pair<int,int>> edges;
array<int,6> J;Count tot=0,mark=0,pas=0,lay=0,ps=0;int mx=0;
bool cycle(B F){
 B q=F;
 while(q){
  int x=__builtin_ctz(q);q&=q-1;
  int a=edges[x].first,b=edges[x].second,U=1<<a,V=0;
  while(U!=V){
   V=U;B z=F^(1u<<x);
   while(z){int j=__builtin_ctz(z);z&=z-1;int ab=(1<<edges[j].first)|(1<<edges[j].second);if(U&ab)U|=ab;}
  }
  if(!(U>>b&1))return false;
 }
 return true;
}
void terminal(B y){
 ++tot;if(__builtin_popcount(y)<7)return;
 mx=max(mx,__builtin_popcount(y));assert(mx==7);++mark;
 if(!cycle(y))return;++pas;
 auto v=J;bool any=false;
 do{
  if(v[0]>v[3]||v[0]>v[1]||v[1]>v[2])continue;
  B U=raw[v[0]]&raw[v[1]]&raw[v[2]],W=raw[v[3]]&raw[v[4]]&raw[v[5]];
  bool ok=true;
  for(int k=0;k<3;k++){
   B H=raw[v[k]]&raw[v[3+k]];
   if((U|H)!=raw[v[k]]||(W|H)!=raw[v[3+k]]){ok=false;break;}
  }
  if(!ok)continue;
  any=true;++lay;
  cout<<y;for(int j:v)cout<<" "<<j;cout<<"\n";
 }while(next_permutation(v.begin(),v.end()));
 ps+=any;
}
void run(int k,int st,C p){
 if(k==6){terminal(p[0]&p[1]&p[2]&p[3]);return;}
 for(int i=st;i<=int(rows.size())-6+k;i++){
  J[k]=i;C q;
  for(int j=0;j<4;j++)q[j]=p[j]|rows[i][j];
  run(k+1,i+1,q);
 }
}
int main(){
 int n;cin>>n;rows.resize(n);raw.resize(n);edges.resize(30);
 for(auto &e:edges)cin>>e.first>>e.second;
 for(int i=0;i<n;i++){cin>>raw[i];for(auto &x:rows[i])cin>>x;}
 run(0,0,{});cerr<<"raw "<<tot<<" maximum "<<mx<<" saturated "<<mark<<" no-bridge "<<pas<<" additive raw portfolios "<<ps<<" additive raw layouts "<<lay<<"\n";
}
