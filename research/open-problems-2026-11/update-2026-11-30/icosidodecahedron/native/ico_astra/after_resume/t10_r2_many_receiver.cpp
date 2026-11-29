/* Complete color width-six maximal rectangle selection across many exact
   native-column sets with one common Gamma_D. This first scan uses only
   the safe real colored binary data, without asserting any optional entry
   positive and without using refined inequalities. */
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <cstdint>
using W=std::uint64_t;
const int K=16;
using B=std::array<W,K>;
B add(B a,const B&b){for(int i=0;i<K;i++)a[i]|=b[i];return a;}
B sub(B a,const B&b){for(int i=0;i<K;i++)a[i]&=~b[i];return a;}
B meet(B a,const B&b){for(int i=0;i<K;i++)a[i]&=b[i];return a;}
void put(B&a,int j){a[j/64]|=1ULL<<(j%64);}
void rem(B&a,int j){a[j/64]&=~(1ULL<<(j%64));}
template<class F>void it(const B&a,F f){for(int i=0;i<K;i++)for(W v=a[i];v;v&=v-1)f(i*64+__builtin_ctzll(v));}
int pc(const B&a){int m=0;for(W v:a)m+=__builtin_popcountll(v);return m;}
int mt(const B&a,const B&b){int m=0;for(int i=0;i<K;++i)m+=__builtin_popcountll(a[i]&b[i]);return m;}
int main(){
 std::array<uint32_t,30> S;for(auto&q:S)std::cin>>q;
 int d,n,K0;while(std::cin>>d>>n>>K0){
  assert(n<=1024);
  std::vector<B>P(n),E(960);B T{},colors[3]={};
  std::vector<int>C(n);std::vector<uint32_t> row(n),col(n);
  for(int z=0;z<n;z++){
   int c;uint32_t r,t;std::cin>>c>>r>>t;C[z]=c;row[z]=r;col[z]=t;put(colors[c],z);put(T,z);
   for(int j=0;j<30;j++)if(t>>j&1){assert((r&S[j])==r);for(int i=0;i<32;i++)if(r>>i&1){put(P[z],j*32+i);put(E[j*32+i],z);}}
  }
  long long visits=0,nr=0,nu=0;std::array<int,3> cnt{};
  for(int x=0;x<K0;x++){
   uint32_t m;std::cin>>m;int c0=__builtin_popcount(m);B a{};
   for(int j=0;j<30;j++)if(m>>j&1)
    for(int i=0;i<32;i++)if(S[j]>>i&1)put(a,j*32+i);
   B L{};for(int z=0;z<n;z++)if(col[z]&m)put(L,z);
   int save[2]={};
   for(int k=2;k<4;k++){
    std::array<int,3> q={1,k,5-k};
    std::vector<int>p;int yes=0;
    auto dfs=[&](auto&&dfs,B allowed,const B&w,int lev)->void{
     ++visits;int cnt=pc(w);
     if(!cnt){yes=1;return;}
     if(!lev)return;
     for(int u=0;u<3;u++)if(!q[u])allowed=sub(allowed,colors[u]);
     std::array<std::array<int,4>,3> cap{};
     it(allowed,[&](int i){int c=C[i],a=mt(P[i],w);for(int j=0;j<q[c];j++)if(a>cap[c][j])std::swap(a,cap[c][j]);});
     int n=0;for(int u=0;u<3;u++)for(int v=0;v<q[u];v++)n+=cap[u][v];if(n<cnt)return;
     int e=-1,mn=10000;it(w,[&](int i){if(mn==0)return;int s=mt(allowed,E[i]);if(s<mn)mn=s,e=i;});
     if(!mn)return;
     assert(e>=0);
     it(meet(allowed,E[e]),[&](int z){if(yes)return;rem(allowed,z);p.push_back(z);--q[C[z]];dfs(dfs,allowed,sub(w,P[z]),lev-1);++q[C[z]];if(!yes)p.pop_back();});
    };
    dfs(dfs,L,a,6);save[k-2]=yes;
    if(yes){std::cout<<"P "<<d<<" "<<m<<" "<<k<<" ";for(int z:p)std::cout<<z<<" ";std::cout<<"\\n";}
   }
   cnt[0]+=!save[0]&&!save[1];cnt[1]+=save[0];cnt[2]+=save[1];
  }
  std::cout<<"C "<<d<<" "<<n<<" "<<K0<<" "<<cnt[0]<<" "<<cnt[1]<<" "<<cnt[2]<<" "<<visits<<std::endl;
 }
}
