/* Required-cell exact CSP for 16 marker groups and at most one extra
   calibrated coefficient shape. All possible simultaneous RRCB choices
   from the two free fibres are dominated, not asserted.
   Records exact support-only portfolios plus pure primal-ray counts. */
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <cstdint>
#include <array>
#include <cassert>
using U=uint16_t;
using S=std::array<U,18>;
using D=std::array<int,16>;
int main(){
 int n,R;std::cin>>n>>R;assert(n==110&&R==84);
 std::vector<U> typ(n);std::vector<int>ge(n);std::vector<std::vector<int>>g(16);
 std::vector<std::vector<bool>>C(n,std::vector<bool>(R));
 for(int j=0;j<n;j++){
  int g0,sz,u;std::cin>>u>>g0>>sz;typ[j]=u;ge[j]=g0;
  if(g0>=0)g[g0].push_back(j);
  while(sz--){int v;std::cin>>v;C[j][v]=true;}
 }
 std::vector<D>M(R);
 for(int k=0;k<R;k++)for(int a=0;a<16;a++){
  assert(g[a].size()==4);for(int i=0;i<4;i++)if(C[g[a][i]][k])M[k][a]|=1<<i;
 }
 std::set<S> out;long long calls=0,leaves=0;std::array<long long,19>nonpure{};
 for(int a=-1;a<n;a++)for(int extra=a;extra<n;extra++){
  std::vector<D> V;for(int k=0;k<R;k++)if((a<0||!C[a][k])&&(extra<0||!C[extra][k]))V.push_back(M[k]);
  auto go=[&](auto&&self,D d)->void{
   ++calls;
   bool ch=true;
   while(ch){
    ch=false;
    for(auto &p:V){
     int e=-1;bool satisfied=false;
     for(int i=0;i<16;i++){
      int a=p[i]&d[i];
      if(a==d[i]){satisfied=true;break;}
      if(a){if(e==-1)e=i;else e=-2;}
     }
     if(satisfied)continue;
     if(e==-1)return;
     if(e>=0){int a=d[e]&p[e];if(a!=d[e])d[e]=a,ch=true;}
    }
   }
   int j=-1,nb=6;for(int i=0;i<16;i++){int ct=__builtin_popcount(d[i]);if(ct>1&&ct<nb)nb=ct,j=i;}
   if(j>=0){
    for(int a=0;a<4;a++)if(d[j]>>a&1){auto w=d;w[j]=1<<a;self(self,w);}
    return;
   }
   ++leaves;S v{};for(int i=0;i<16;i++){assert(d[i]>0);v[i]=typ[g[i][__builtin_ctz(d[i])]];}
   if(a>=0)v[16]=typ[a];if(extra>=0)v[17]=typ[extra];
   std::sort(v.begin(),v.end());if(out.insert(v).second){
    int w=0;for(int q:v)if(__builtin_popcount(q)>1)w++;nonpure[w]++;
   }
  };
  D d0;d0.fill(15);go(go,d0);
 }
 std::cout<<"C "<<calls<<" "<<leaves<<" "<<out.size();for(auto a:nonpure)std::cout<<" "<<a;std::cout<<"\n";
 for(auto v:out){for(auto s:v)std::cout<<s<<" ";std::cout<<"\n";}
}
