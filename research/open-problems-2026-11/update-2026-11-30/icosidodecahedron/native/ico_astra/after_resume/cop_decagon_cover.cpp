/* Portable exact (boolean + Q(phi) private-pair comparison table) physical
   submatrix cover scan, independent of the Python DFS in t10_coplanar9. */
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <cstdint>
#include <functional>
using W=uint64_t;
using B=std::array<W,6>;
B add(B a,const B&b){for(int i=0;i<6;i++)a[i]|=b[i];return a;}
B sub(B a,const B&b){for(int i=0;i<6;i++)a[i]&=~b[i];return a;}
B meet(B a,const B&b){for(int i=0;i<6;i++)a[i]&=b[i];return a;}
std::vector<int> bits(B a){std::vector<int>v;for(int i=0;i<6;i++)while(a[i]){W b=a[i]&-a[i];v.push_back(i*64+__builtin_ctzll(b));a[i]^=b;}return v;}
void put(B&a,int j){a[j/64]|=1ULL<<(j%64);}
void pop0(B&a,int j){a[j/64]&=~(1ULL<<(j%64));}
int pc(const B&a){int m=0;for(W v:a)m+=__builtin_popcountll(v);return m;}
int main(){
 int n,k,ref;while(std::cin>>n>>k>>ref){
 assert(n<=384&&k<=384);std::vector<B>L(k),E(n),F(n);B N{},T{};for(int i=0;i<n;i++)put(N,i);for(int j=0;j<k;j++)put(T,j);
 for(int j=0;j<k;j++){int r,x;std::cin>>r;while(r--){std::cin>>x;assert(x<n);put(L[j],x);put(E[x],j);}}
 for(int j=0;j<n;j++){int r,x;std::cin>>r;while(r--){std::cin>>x;assert(x<n);put(F[j],x);}}
 long long nodes=0,term=0;
 std::vector<int>A0;bool found=false,sma=false;
 auto dfs=[&](auto&& dfs,B al,B m,int q)->void{
  ++nodes;auto unc=sub(N,m);int h0=pc(unc);
  if(!h0){
   ++term;if(!ref){found=true;return;}
   if(q>0){sma=true;return;}
   for(int i:A0){
    B bb=L[i];for(int k:A0)if(k!=i)bb=sub(bb,L[k]);
    for(int x:bits(bb))if(pc(meet(bb,F[x])))return;
   }
   found=true;return;
  }
  if(!q)return;
  std::array<int,7>d{};
  for(int j:bits(al)){
   int a=pc(meet(unc,L[j]));
   for(int k=0;k<q;k++)if(a>d[k])std::swap(a,d[k]);
  }
  int sum=0;for(int j=0;j<q;j++)sum+=d[j];if(sum<h0)return;
  B Br{};int mmin=999;
  for(int j:bits(unc)){
   auto z=meet(al,E[j]);int s=pc(z);if(s<mmin)Br=z,mmin=s;if(s<=1)break;
  }
  for(int j:bits(Br)){
   pop0(al,j);A0.push_back(j);dfs(dfs,al,add(m,L[j]),q-1);if(found||sma)return;A0.pop_back();
  }
 };
 dfs(dfs,T,B{},ref?6:5);
 std::cout<<n<<" "<<k<<" "<<ref<<" "<<nodes<<" "<<term<<" "<<found<<" "<<sma;
 if(found)for(int x:A0)std::cout<<" "<<x;std::cout<<std::endl;
 }
}
