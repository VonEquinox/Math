#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <set>
#include <cstdint>
using M=uint32_t;using R=std::array<M,4>;using X=std::pair<M,int>;
int pop(M j){return __builtin_popcount(j);}
R merge(R r,const R&s){for(int i=0;i<4;++i)r[i]|=s[i];return r;}
M cover(const R&r){return r[0]&r[1]&r[2]&r[3];}
int main(){
 std::vector<M>S(30),T;for(auto&s:S)std::cin>>s;
 for(M m=1;m<4096;++m){int a=0;for(M s:S)a+=(m&s)==m;if(a>=2)T.push_back(m);}
 assert(T.size()==62);
 std::vector<R>R0(62);
 for(int j=0;j<30;++j){
  assert(pop(S[j])==4);for(int i=0;i<62;++i)if((S[j]&T[i])==T[i]){
   M t=S[j];for(int r=0;r<4;++r){M b=t&-t;t-=b;if(T[i]&b)R0[i][r]|=1u<<j;}
  }
 }
 std::array<std::array<int,31>,4> hist{};
 int n=0;
 for(int a=0;a<62;++a)for(int b=a+1;b<62;++b){
  ++n;const R base=merge(R0[a],R0[b]);M mask=cover(base);
  std::array<std::vector<X>,5>L;
  auto ins=[&](const R&r,int k){M x=cover(r)&~mask;if(pop(x)>k)L[k].push_back({x,k});};
  for(int i=0;i<62;++i){
   auto x=merge(base,R0[i]);ins(x,1);
   for(int j=i+1;j<62;++j){
    auto y=merge(x,R0[j]);ins(y,2);
    for(int k=j+1;k<62;++k){
     auto z=merge(y,R0[k]);ins(z,3);
     for(int l=k+1;l<62;++l)ins(merge(z,R0[l]),4);
    }
   }
  }
  std::array<std::vector<X>,5> B;B[0].push_back({0,0});
  for(int k=1;k<5;++k){auto&v=L[k];std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());B[k]=B[k-1];B[k].insert(B[k].end(),v.begin(),v.end());}
  const int start=pop(mask);
  auto two=[&](int a0,int b0){int mx=start+a0+b0;for(auto x:B[a0])for(auto y:B[b0])mx=std::max(mx,start+a0+b0+pop(x.first|y.first)-x.second-y.second);return mx;};
  auto three=[&](int a0,int b0,int c0){int mx=start+a0+b0+c0;for(auto x:B[a0])for(auto y:B[b0])for(auto z:B[c0])mx=std::max(mx,start+a0+b0+c0+pop(x.first|y.first|z.first)-x.second-y.second-z.second);return mx;};
  int q[]={two(4,2),two(3,3),three(4,1,1),three(2,2,2)};
  for(int i=0;i<4;++i){assert(q[i]<=10);++hist[i][q[i]];}
 }
 assert(n==1891);
 for(int i=0;i<4;++i){std::cout<<"class "<<i<<": ";for(int j=0;j<=30;++j)if(hist[i][j])std::cout<<j<<":"<<hist[i][j]<<" ";std::cout<<"\n";}
 std::cout<<"PASS all 1,891 actual pairs, at most ten genuine failed columns\n";
}
