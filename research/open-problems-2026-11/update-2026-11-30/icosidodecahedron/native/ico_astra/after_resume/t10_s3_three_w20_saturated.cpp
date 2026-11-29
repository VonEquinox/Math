#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <map>
#include <set>
#include <cstdint>
#include <cassert>
using namespace std;using B=uint32_t;using U=uint64_t;
struct CF{B m,nd;int s;};vector<CF>F;
pair<int,int>E[30],K6[30];B ee[30],att[64];int deg[64];
struct Group{B F,N,Q;int s;};
struct L{B A[8];int upper[3];};
vector<L>label_domain;
long long test=0,ex=0,root0=0;
bool match(const L&l, B a,B b,B c){
 B P[8]={0,a&~(b|c),b&~(a|c),a&b&~c,c&~(a|b),a&c&~b,b&c&~a,a&b&c};
 B U[8]={};
 int used=0;
 for(int i=1;i<8;i++)if(P[i]){
  U[i]=l.A[i];
  int q=__builtin_popcount(P[i]);if(__builtin_popcount(U[i])<q)return false;
  used|=1<<i;
 }
 for(int i=used;i;i=(i-1)&used){
  int q=0;B r=0;
  for(int j=i;j;j&=j-1){int h=__builtin_ctz(j);q+=__builtin_popcount(P[h]);r|=U[h];}
  if(__builtin_popcount(r)<q)return false;
 }
 return true;
}
int main(){
 for(auto&r:K6)cin>>r.first>>r.second;
 int n;cin>>n;
 for(int i=0;i<n;i++){
  B p,N=0;cin>>p;
  for(B q=p;q;q&=q-1){auto [a,b]=K6[__builtin_ctz(q)];N|=(1u<<a)|(1u<<b);}F.push_back({p,N,__builtin_popcount(p)});
 }
 int m;cin>>m;label_domain.resize(m);
 for(auto &l:label_domain){
  int last=0;
  for(int p=1;p<8;p++){
   int f;cin>>f;
   for(int r=0;r<f;r++){for(int q=p;q;q=(q-1)&p)l.A[q]|=1u<<last;last++;}
  }
  assert(last<=19);
  for(int i=0;i<3;i++)l.upper[i]=__builtin_popcount(l.A[1<<i]);
 }
 int n0;cin>>n0;
 for(int i=0;i<n0;i++){
  int n;cin>>n;vector<int>roots(n);for(auto &b:roots)cin>>b;
  fill(deg,deg+64,0);fill(att,att+64,0);int j=0;
  for(auto &e:E){cin>>e.first>>e.second;auto [a,b]=e;++deg[a];++deg[b];att[a]|=1u<<j;att[b]|=1u<<j;++j;}
  B S=0;int slots[64];fill(slots,slots+64,-1);n=0;
  for(int a=0;a<32;a++)if(deg[a]>=2){S|=1u<<a;slots[a]=n++;}
  assert(n==14);int p=14;B inside=0;
  for(int j=0;j<30;j++){auto [a,b]=E[j];if(slots[a]>=0&&slots[b]>=0){inside|=1u<<j;ee[j]=(1u<<slots[a])|(1u<<slots[b]);}else ee[j]=1u<<p++;}
  assert(p==20);
  for(int b:roots){
   ++root0;assert(slots[b]>=0);B rb=1u<<slots[b];
   vector<Group>D[6];
   for(auto [f,nd,k]:F){
    B ff=0;for(B u=f;u;u&=u-1)ff|=ee[__builtin_ctz(u)];
    ff&=~rb;
    D[k].push_back({f,nd,ff,k});
   }
   for(int z=0;z<m;z++){
    const L&g=label_domain[z];
    vector<Group>A[3];
    for(int t=0;t<3;t++)for(int k=2;k<=5;k++){
     if(k>g.upper[t]&&!(k==5&&g.upper[t]==4))continue;
     for(auto u:D[k]){
      if(__builtin_popcount(u.Q)>g.upper[t])continue;
      if(k==5&&g.upper[t]==4&&__builtin_popcount(u.F&att[b])<3)continue;
      A[t].push_back(u);
     }
    }
    for(auto x:A[0])for(auto y:A[1])if(!(x.F&y.F))
     for(auto w:A[2]){
      if(x.s+y.s+w.s<11||w.F&(x.F|y.F)||(x.N|y.N|w.N)!=63)continue;
      ++test;
      if(!match(g,x.Q,y.Q,w.Q))continue;
      ++ex;
      cout<<i<<" "<<b<<" "<<z<<" "<<x.F<<" "<<y.F<<" "<<w.F<<"\n";
     }
   }
  }
 }
 cerr<<"actual W20 N19 scope types "<<m<<" root classes "<<root0<<" feasible native group counts "<<test<<" physical mandatory identity Hall left "<<ex<<"\n";
}
