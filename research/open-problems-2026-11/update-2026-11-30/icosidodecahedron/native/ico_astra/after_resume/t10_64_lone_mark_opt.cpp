#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <unordered_set>
using U=uint32_t;
U S[30],A[32];
U touch(U m){U z=0;while(m){int i=__builtin_ctz(m);z|=A[i];m&=m-1;}return z;}
int pc(U m){return __builtin_popcount(m);}
int main(){
 int N;std::cin>>N;for(auto&x:S)std::cin>>x;for(auto &x:A)std::cin>>x;
 std::vector<std::array<int,16>> W(N);for(auto&v:W)for(auto&x:v)std::cin>>x;
 std::vector<U>L={~0u};
 for(auto&w:W){
  std::unordered_set<U> A0;
  for(U m:L){
   int u=0;std::vector<int> v;
   for(int j:w)if((m&S[j])==m)u++;else v.push_back(j);
   if(u>=5){A0.insert(m);continue;}
   auto dfs=[&](auto &&dfs,U s,int i,int d)->void{
    if(pc(touch(s))<11)return;
    if(d==0){A0.insert(s);return;}
    for(int j=i;j+d<=int(v.size());j++)dfs(dfs,s&S[v[j]],j+1,d-1);
   };
   dfs(dfs,m,0,5-u);
  }
  std::vector<U>M(A0.begin(),A0.end());std::sort(M.begin(),M.end(),[](U x,U y){int a=pc(x),b=pc(y);return a!=b?a>b:x<y;});
  L.clear();for(U m:M){
   bool ok=true;for(U a:L)if((m&a)==m){ok=false;break;}
   if(ok)L.push_back(m);
  }
  std::cout<<"remaining whole raw support choices "<<A0.size()<<" "<<L.size()<<std::endl;
 }
 for(U m:L)std::cout<<m<<" "<<touch(m)<<"\n";
}
