/* Three families share the actual raw original source slots, not merely
   separately representable square arrays. All maximum supports are only
   allowed sets. Enforce fixed H3-native four/five small masks, genuine
   original sign equations and exact coflow (no-bridge) big mask condition. */
#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <iostream>
#include <map>
#include <cassert>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
using U=uint32_t;
int pc(U x){return __builtin_popcount(x);}
struct W{U z,p;};
U raw[65536],touch0[32],PP[30],QQ[30];
int E[30][2];
U touch(U m){U h=0;while(m){int i=__builtin_ctz(m);m&=m-1;h|=touch0[i];}return h;}
U prop(U m,U fail){
 U a=m;
 do{
  a=m;
  for(int j=0;j<30;j++)if(!(fail>>j&1)){
   if(!(m&PP[j]))m&=~QQ[j];
   if(!(m&QQ[j]))m&=~PP[j];
  }
 }while(m!=a);
 return m;
}
bool flow(U j){
 // Irreducible true scalar flow needs all edges to be in cycles.
 for(U v=j;v;v&=v-1){
  int x=__builtin_ctz(v);U he=1u<<E[x][0];
  U a;
  do{
   a=he;
   for(U b=j^(1u<<x);b;b&=b-1){int y=__builtin_ctz(b);U s=(1u<<E[y][0])|(1u<<E[y][1]);if(s&he)he|=s;}
  }while(a!=he);
  if(!(he>>E[x][1]&1))return false;
 }
 return true;
}
bool nodes(U j){
 U m=0;for(U v=j;v;v&=v-1){int x=__builtin_ctz(v);m|=1u<<E[x][0];m|=1u<<E[x][1];}return m==63;
}
template<int N>using L=std::array<int,N>;
const int ix[16][3]={
 {0,2,-1},{0,3,-1},{0,4,-1},{1,2,-1},{1,3,-1},{1,4,-1},
 {5,7,-1},{5,8,-1},{6,7,-1},{6,8,-1},
 {5,2,9},{5,3,9},{5,4,9},{6,2,9},{6,3,9},{6,4,9}};
int main(){
 U basis[16];for(auto &x:basis)std::cin>>x;for(auto&x:touch0)std::cin>>x;for(int j=0;j<30;j++)std::cin>>PP[j]>>QQ[j]>>E[j][0]>>E[j][1];
 for(U p=1;p<65536;p++){U b=p&-p;raw[p]=raw[p^b]|basis[__builtin_ctz(b)];}
 int nc;std::cin>>nc;
 std::vector<std::pair<U,U>>C(nc*2);for(int i=0;i<nc;i++){std::cin>>C[2*i].first>>C[2*i].second;C[2*i+1]={C[2*i].second,C[2*i].first};}
 std::unordered_map<U,bool> cache;
 auto chk=[&](U a,U b){
  if(a==b)return true;if(a>b)std::swap(a,b);
  U key=a|(b<<16);
  if(auto i=cache.find(key);i!=cache.end())return i->second;
  U p=a&~b,q=b&~a;
  for(auto [c,d]:C)if((c&a)==c&&(d&b)==d){p&=~c;q&=~d;if(!(p|q))break;}
  return cache[key]=!(p|q);
 };
 int ne;std::cin>>ne;std::vector<U>small(ne);for(auto&d:small)std::cin>>d;
 int n;std::cin>>n;std::set<std::array<U,12>> out;
 long long tt=0,aa=0,bb=0,cc=0,dd=0,mk=0,ph=0;
 for(int l=0;l<n;l++){
  int id;U X,Y,Z;std::cin>>id>>X>>Y>>Z;
  U T[17],w[17],f[17];for(int i=0;i<17;i++){std::cin>>T[i];w[i]=raw[T[i]];f[i]=T[i]?~w[i]:0;}
  auto square=[&](int a,int b,int c,int d){
   U x=f[a]|f[c],y=f[b]|f[d],l=f[a]|f[b],r=f[c]|f[d];
   if((x&((l&w[a])|(r&w[c])))|(y&((l&w[b])|(r&w[d]))))return false;
   return !(T[a]&&T[b]&&T[c]&&T[d])||chk(T[a]|T[d],T[b]|T[c]);
  };
  auto base=[](U m){L<6>t{};int o=0;while(m){t[o++]=__builtin_ctz(m);m&=m-1;}assert(o==6);return t;};
  auto grids=[&](U m,bool canon){
   auto s=base(m);std::vector<L<6>>v;
   auto n=s[0];
   do {
    if(canon&&s[0]!=n)break;
    if(canon&&s[1]>s[2])continue;
    if(square(s[0],s[3],s[1],s[4])&&square(s[0],s[3],s[2],s[5])&&square(s[1],s[4],s[2],s[5]))v.push_back(s);
   }while(std::next_permutation(s.begin(),s.end()));
   return v;
  };
  auto GG=grids(X,false),LL=grids(Z,false);
  L<4>b{};{int o=0;for(U m=Y;m;m&=m-1)b[o++]=__builtin_ctz(m);assert(o==4);}
  std::vector<L<4>>B;
  do {if(square(b[0],b[2],b[1],b[3]))B.push_back(b);}while(std::next_permutation(b.begin(),b.end()));
  assert(!LL.empty()&&!B.empty());
  // Need not assume any factor is equivariant. Slot permutations merely
  // rename the actual ten source variables and preserve the incidence.
  for(auto a:GG)for(auto b:B)for(auto c:LL){
   ++tt;int q[16];for(int i=0;i<6;i++)q[i]=a[i],q[10+i]=c[i];for(int i=0;i<4;i++)q[6+i]=b[i];
   bool ok=true;
   for(int r=0;r<32&&ok;r++){
    int zero=0;
    for(int i=0;i<16;i++)if(f[q[i]]>>r&1)
     for(int j:ix[i])if(j>=0)zero|=1<<j;
    for(int i=0;i<16&&ok;i++)if(w[q[i]]>>r&1){
     bool any=false;for(int j:ix[i])if(j>=0&&!(zero>>j&1))any=true;
     if(!any)ok=false;
    }
   }
   if(!ok)continue;
   U U0[10];for(auto &z:U0)z=~0u;
   for(int i=0;i<16;i++)for(int k:ix[i])if(k>=0)U0[k]&=~f[q[i]];
   ++aa;
   U A=touch(U0[9]),B=touch(U0[9]);for(int i=0;i<5;i++)B&=touch(U0[i]);for(int i=5;i<9;i++)A&=touch(U0[i]);
   if(pc(A)<6||pc(B)<4||pc(A|B)<11)continue;
   ++bb;
   for(U d:small)if((d&B)==d&&pc(A&~d)>=11-pc(d)){
    ++cc;
    auto u=U0;U en=~0u;
    for(int i=0;i<5;i++)en&=touch(prop(u[i],d));
    if((en&d)!=d)continue;
    ++dd;U m=A&~d;
    std::vector<int>ix;for(U r=m;r;r&=r-1)ix.push_back(__builtin_ctz(r));
    for(int k=11-pc(d);k<=8;k++){
     auto dfs=[&](auto&& dfs,int i,int n,U v)->void{
      if(n){
       for(int a=i;a+n<=int(ix.size());a++)dfs(dfs,a+1,n-1,v|(1u<<ix[a]));
       return;
      }
      ++mk;
      if(!flow(v)||!nodes(v|d))return;
      ++ph;U g=~0u;for(int j=5;j<9;j++)g&=touch(prop(u[j],v));
      if((g&v)!=v)return;
      if((touch(prop(u[9],v|d))&(v|d))!=(v|d))return;
      std::array<U,12>L={};for(int j=0;j<10;j++)L[j]=u[j];L[10]=v;L[11]=d;
      if(out.insert(L).second){
        std::cout<<"P "<<id<<" "<<v<<" "<<d;for(int j:q)std::cout<<" "<<j;for(int j=0;j<10;j++)std::cout<<" "<<u[j];
        std::cout<<"\n";
      }
     };dfs(dfs,0,k,0);
    }
   }
  }
 }
 std::cout<<"C aligned "<<tt<<" native-compatible-origins "<<aa<<" enough-native-failures "<<bb<<" small-failure-masks "<<cc<<" actual-propagation-small "<<dd<<" physical-large-subsets "<<mk<<" large-coflow "<<ph<<" exact-superset-remaining "<<out.size()<<"\n";
}
