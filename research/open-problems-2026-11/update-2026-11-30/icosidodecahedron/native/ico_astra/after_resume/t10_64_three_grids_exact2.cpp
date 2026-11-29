/* The last profile needs three simultaneous additive grids, of shapes
   chosen from a single rank-six calibrated portfolio of 17. Two 2×3
   families, one 2×2. Unknown unused shape imposes no raw signs. */
#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <iostream>
#include <map>
#include <cassert>
#include <cstdint>
#include <unordered_map>
using U=uint32_t;
int pc(U x){return __builtin_popcount(x);}
struct W{U z,p;};
struct E{int a,b;U i,zz;};
U raw[65536],H[65536],O[32],basis[16],T0[30];
U reach(U m){U h=0;while(m){int i=__builtin_ctz(m);m&=m-1;h|=O[i];}return h;}
int main(){
 for(auto&x:basis)std::cin>>x;for(auto&x:O)std::cin>>x;for(auto&x:T0)std::cin>>x;
 for(U p=1;p<65536;p++){U b=p&-p;raw[p]=raw[p^b]|basis[__builtin_ctz(b)];for(int j=0;j<30;j++)if((p&T0[j])==p)H[p]|=1u<<j;}

 int NC;std::cin>>NC;std::vector<std::pair<U,U>>C(NC*2);for(int i=0;i<NC;i++){std::cin>>C[2*i].first>>C[2*i].second;C[2*i+1]={C[2*i].second,C[2*i].first};}
 std::unordered_map<U,bool>cc;
 auto exact=[&](U p,U q){
   if(p==q)return true;
   if(p>q)std::swap(p,q);
   U z=p|(q<<16);
   auto it=cc.find(z);if(it!=cc.end())return it->second;
   U pk=p&~q,qk=q&~p;
   for(auto [a,b]:C)if((a&p)==a&&(b&q)==b){
    pk&=~a;qk&=~b;
    if(!(pk|qk))break;
   }
   return cc[z]=!(pk|qk);
 };
 int N;std::cin>>N;
 int cnt=0,aa=0,bb=0,dd=0,rs=0,r0=0,total=0;long long c6=0,c4=0,gg=0;
 std::map<int,int>hist;
 for(int t=0;t<N;t++){
  std::array<U,17>A;for(auto&k:A)std::cin>>k;
  W w[17];
  for(int j=0;j<17;j++)w[j]={A[j]?(~raw[A[j]]):0,raw[A[j]]};
  std::vector<E> duo;for(int i=0;i<17;i++)for(int j=0;j<17;j++)if(i!=j)duo.push_back({i,j,(1u<<i)|(1u<<j),w[i].z|w[j].z});
  int n=duo.size();
  std::vector<std::vector<int>>adj(n);std::set<U>P4,P6;
  auto good=[&](const E&x,const E&y){
   if(x.i&y.i)return false;
   W a=w[x.a],b=w[x.b],c=w[y.a],d=w[y.b];

   if(((a.z|c.z)&((x.zz&a.p)|(y.zz&c.p)))|((b.z|d.z)&((x.zz&b.p)|(y.zz&d.p))))return false;
   if(!A[x.a]||!A[x.b]||!A[y.a]||!A[y.b])return true;
   return exact(A[x.a]|A[y.b],A[x.b]|A[y.a]);
  };
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(good(duo[i],duo[j]))adj[i].push_back(j),P4.insert(duo[i].i|duo[j].i);
  for(int i=0;i<n;i++)for(int zi=0;zi<int(adj[i].size());zi++){
   int j=adj[i][zi],p=0,q=zi+1;
   while(p<int(adj[j].size())&&q<int(adj[i].size())){
    int x=adj[j][p],y=adj[i][q];
    if(x<y){++p;continue;}if(x>y){++q;continue;}
    P6.insert(duo[i].i|duo[j].i|duo[x].i);++p;++q;
   }
  }
  const U F=(1u<<17)-1;
  aa+=!P4.empty();bb+=!P6.empty();c4+=P4.size();c6+=P6.size();
  bool any6=false,three=false,lone=false,qcal=false;
  for(U x:P6)for(U y:P6){
   if(x&y)continue;
   any6=true;U c=F^(x|y);
   int co=0;
   for(U d=c;d;d&=d-1){
    U r=d&-d,f=c^r;
    if(P4.count(f)){
     three=true;
     int k=__builtin_ctz(r);
     if(pc(H[A[k]])<2)continue;
     qcal=true;
     if(!co){U m=~0u;for(U z=y;z;z&=z-1){int j=__builtin_ctz(z);if(A[j])m&=raw[A[j]];}co=pc(reach(m))+1;}
     hist[co-1]++;
     if(co-1>=11){
      lone=true;++gg;std::cout<<"P "<<t<<" "<<x<<" "<<f<<" "<<y<<" "<<k<<" "<<co-1<<"\n";
     }
    }
   }
  }
  dd+=any6;rs+=three;r0+=qcal;cnt+=lone;total++;
 }
 std::cout<<"C "<<total<<" any-square "<<aa<<" any-2x3 "<<bb<<" all-squares "<<c4<<" all-grids "<<c6<<" two-disjoint-2x3 "<<dd<<" all-three "<<rs<<" actual-two-user-calibrated "<<r0<<" lone-residual-enough "<<cnt<<" binary-plans "<<gg<<"\n";
 for(auto[s,n]:hist)std::cout<<s<<":"<<n<<" ";std::cout<<"\n";
}
