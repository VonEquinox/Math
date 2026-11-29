/* Related to the ordinary cover DFS but each inflated rectangle has an
   original source color: one Gamma_0, two one-axis positive, three negative
   (or reverse). Private products are checked only after six raw rectangles.
   Safe duplicate inflation because these 8-column matrices have binary
   minimum at least six, independently checked by cop_decagon_cover.py 8. */
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <cstdint>
#include <cstring>
using W=uint64_t;
using B=std::array<W,8>;
B add(B a,const B&b){for(int i=0;i<8;i++)a[i]|=b[i];return a;}
B sub(B a,const B&b){for(int i=0;i<8;i++)a[i]&=~b[i];return a;}
B meet(B a,const B&b){for(int i=0;i<8;i++)a[i]&=b[i];return a;}
std::vector<int>bits(B a){std::vector<int>v;for(int i=0;i<8;i++)while(a[i]){W b=a[i]&-a[i];v.push_back(i*64+__builtin_ctzll(b));a[i]^=b;}return v;}
void put(B&a,int j){a[j/64]|=1ULL<<(j%64);}
void pop0(B&a,int j){a[j/64]&=~(1ULL<<(j%64));}
int pc(const B&a){int m=0;for(W v:a)m+=__builtin_popcountll(v);return m;}
int main(){
 int n,k,ref,id,p0;while(std::cin>>id>>n>>k>>ref>>p0){
 assert(n<=512&&k<=512&&(p0==2||p0==3));std::vector<B>L(k),E(n),F(n);B N{},T{};std::vector<int>clr(k),types(k);B color[3]={};for(int i=0;i<n;i++)put(N,i);for(int j=0;j<k;j++)put(T,j);
 for(int j=0;j<k;j++){int r,x,c,b;std::cin>>c>>b>>r;assert(c>=0&&c<3);clr[j]=c;types[j]=b;put(color[c],j);while(r--){std::cin>>x;assert(x<n);put(L[j],x);put(E[x],j);}}
 for(int j=0;j<n;j++){int r,x;std::cin>>r;while(r--){std::cin>>x;assert(x<n);put(F[j],x);}}
 std::array<int,3> rem={1,p0,5-p0};
 std::vector<B> same(k);
 for(int j=0;j<k;j++)for(int r=0;r<k;r++)if(types[r]==types[j])put(same[j],r);
 long long nodes=0,term=0;
 std::vector<int>A0;bool found=false,sma=false;
 auto privateok=[&]()->bool{
  for(int h=0;h<int(A0.size());h++){
   int i=A0[h];if(i<0)continue;B bb=L[i];
   for(int g=0;g<int(A0.size());g++)if(g!=h&&A0[g]>=0)bb=sub(bb,L[A0[g]]);
   for(int x:bits(bb))if(pc(meet(bb,F[x])))return false;
  }
  return true;
 };
 auto padding=[&](auto&&self,int q)->bool{
   if(!q)return privateok();
   int c=0;while(c<3&&!rem[c])c++;
   assert(c<3);
   --rem[c];
   A0.push_back(-1);if(self(self,q-1)){++rem[c];return true;}A0.pop_back();
   for(int j:bits(color[c])){
    A0.push_back(j);if(self(self,q-1)){++rem[c];return true;}A0.pop_back();
   }
   ++rem[c];return false;
 };
 auto dfs=[&](auto&& dfs,B al,B m,int q)->void{
  ++nodes;auto unc=sub(N,m);int h0=pc(unc);
  if(!h0){
   ++term;if(!ref){found=true;return;}
   if(q>0){if(padding(padding,q))found=true;return;}
   found=privateok();return;
  }
  if(!q)return;
  for(int c=0;c<3;c++)if(!rem[c])al=sub(al,color[c]);
  std::array<int,7>d[3]={};
  for(int j:bits(al)){
   int c=clr[j],a=pc(meet(unc,L[j]));
   for(int k=0;k<rem[c];k++)if(a>d[c][k])std::swap(a,d[c][k]);
  }
  int sum=0;for(int c=0;c<3;c++)for(int j=0;j<rem[c];j++)sum+=d[c][j];if(sum<h0)return;
  B Br{};int mmin=999;
  for(int j:bits(unc)){
   auto z=meet(al,E[j]);int s=pc(z);if(s<mmin)Br=z,mmin=s;if(s<=1)break;
  }
  for(int j:bits(Br)){
   pop0(al,j);A0.push_back(j);--rem[clr[j]];
   dfs(dfs,sub(al,same[j]),add(m,L[j]),q-1);if(found||sma)return;
   ++rem[clr[j]];A0.pop_back();
  }
 };
 dfs(dfs,T,B{},6);
 std::cout<<id<<" "<<p0<<" "<<n<<" "<<k<<" "<<ref<<" "<<nodes<<" "<<term<<" "<<found<<" "<<sma;
 if(found)for(int x:A0)std::cout<<" "<<x;std::cout<<std::endl;
 }
}
