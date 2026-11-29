#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <map>
#include <set>
#include <cstdint>
#include <cassert>
using namespace std;using B=uint32_t;using U=uint64_t;
struct CF{B m,nd;int s;};
vector<CF>F;
pair<int,int>E[30],K6[30];U ee[30],vic[64];B att[64];int deg[64];
struct G{B f,nd;U u;int k,n;};
int pop(U x){return __builtin_popcountll(x);}
int main(){
 for(auto &e:K6)cin>>e.first>>e.second;
 int c;cin>>c;
 for(int i=0;i<c;i++){
  B m,n=0;cin>>m;
  for(B q=m;q;q&=q-1){auto [a,b]=K6[__builtin_ctz(q)];n|=(1u<<a)|(1u<<b);}
  F.push_back({m,n,pop(m)});
 }
 int N;cin>>N;assert(N==16);
 long long sat=0,roots=0,l0=0,l1=0,good=0,mod=0;map<int,int>H;
 for(int i=0;i<N;i++){
  fill(deg,deg+64,0);fill(att,att+64,0);int k=0;
  for(auto &e:E){cin>>e.first>>e.second;auto [a,b]=e;++deg[a];++deg[b];att[a]|=1u<<k;att[b]|=1u<<k;ee[k++]=(1ull<<a)|(1ull<<b);}
  vector<int>X;for(k=0;k<64;k++)if(deg[k]>=2)X.push_back(k);
  assert(X.size()==14);
  for(int j=0;j<(1<<X.size());j++){
   U V=0;for(int a=0;a<int(X.size());a++)if(j>>a&1)V|=1ull<<X[a];
   B desc=0;
   for(int a=0;a<30;a++)if((ee[a]&V)==ee[a])desc|=1u<<a;
   if(pop(desc)-pop(V)!=4)continue;
   ++sat;
   for(U w=V;w;w&=w-1){
    int b=__builtin_ctzll(w);++roots;
    vector<G> fit[6];
    for(auto q:F){
     if(q.s==5&&pop(att[b]&q.m)<3)continue;
     U U0=0;
     for(B z=q.m&desc;z;z&=z-1)U0|=ee[__builtin_ctz(z)];
     U0&=~(1ull<<b);
     int n=pop(q.m&~desc)+pop(U0);
     if(n>(q.s==2?2:4))continue;
     fit[q.s].push_back({q.m,q.nd,U0,q.s,n});
    }
    for(auto x:fit[2])for(auto y:fit[5]){
     if((x.f&y.f)||(x.u&y.u))continue;
     ++l0;
     for(int z=4;z<=5;z++)for(auto q:fit[z]){
      if((q.f&(x.f|y.f))||(q.u&(x.u|y.u)))continue;
      ++l1;
      if((q.nd|x.nd|y.nd)!=63)continue;
      ++good;
      cout<<i<<" "<<V<<" "<<b<<" "<<x.f<<" "<<y.f<<" "<<q.f<<"\n";
     }
    }
   }
  }
 }
 cerr<<"W26 exact full 26 shape budget, "<<sat<<" shared subsets, "<<roots<<" root types, pair candidates "<<l0<<" triple equivalents "<<l1<<" genuine full-node "<<good<<"\n";
}
