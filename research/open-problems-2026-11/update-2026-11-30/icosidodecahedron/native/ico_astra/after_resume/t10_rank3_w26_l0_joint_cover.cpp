#include "t11_active_exact.hpp"
#include <array>
#include <algorithm>
#include <numeric>
#include <unordered_map>
#include <map>
#include <set>
using namespace std;
const int N=9;
long long vis=0;
using U=uint64_t;
unordered_map<U,bool> cache;
bool can(B R,B d) {
 U q=(U(R)<<32)|d;
 auto i=cache.find(q);
 if(i!=cache.end())return i->second;
 return cache[q]=any_active(R,ALL30^d);
}
bool hit(const vector<int> &L,int n){
 vector<int>D[N];
 for(int i:L)for(int j=0;j<N;j++)if(i>>j&1)D[j].push_back(i);
 int w=0;
 for(int i:L)w=max(w,__builtin_popcount((unsigned)i));
 if(n*w<3*N)return false;
 for(int I=1;I<(1<<N);I++){
  int mx=0;for(int i:L)mx=max(mx,__builtin_popcount((unsigned)(i&I)));
  if(n*mx<3*__builtin_popcount((unsigned)I))return false;
 }
 unordered_map<B,int>no;
 auto run=[&](auto&&run,B u,int n)->bool{
  if(!u)return true;
  if(!n)return false;
  auto p=no.find(u);
  if(p!=no.end()&&p->second>=n)return false;
  ++vis;
  int k=-1,b=1000,sz=0;B Q=0;
  for(int i=0;i<N;i++){
   int x=(u>>(2*i))&3;sz+=x;
   if(x==0)continue;
   if(x>n)return false;
   Q|=1u<<i;
   if(int(D[i].size())<b)k=i,b=D[i].size();
  }
  int m=0;
  for(int i:L)m=max(m,__builtin_popcount((unsigned)(i&Q)));
  if(n*m<sz)return false;
  for(B i:D[k]){
   B v=0;
   for(B a=i&Q;a;a&=a-1)v|=1u<<(2*__builtin_ctz(a));
   if(run(run,u-v,n-1))return true;
  }
  no[u]=n;return false;
 };
 return run(run,(1u<<(2*N))-1,n);
}
int main(){
 setup();
 int n;cin>>n;map<int,long long>m;long long C=0,F=0;
 for(int id=0;id<n;id++){
  B R[N],D[N];for(B&q:R)cin>>q;for(B&q:D)cin>>q;
  B rr[1<<N],dd[1<<N];bool ok[1<<N]={};rr[0]=~B(0);dd[0]=0;ok[0]=1;
  for(int i=1;i<(1<<N);i++){
   int l=i&-i,j=__builtin_ctz(l),m=i^l;
   if(!ok[m])continue;
   rr[i]=rr[m]&R[j];dd[i]=dd[m]|D[j];
   ok[i]=can(rr[i],dd[i]);
  }
  vector<int>L;
  for(int i=1;i<(1<<N);i++)if(ok[i]){
   bool yes=true;
   for(B u=((1u<<N)-1)^i;u;u&=u-1)if(ok[i|(u&-u)]){yes=false;break;}
   if(yes)L.push_back(i);
  }
  int max0=0;for(int i:L)max0=max(max0,__builtin_popcount((unsigned)i));m[max0]++;
  ++C;
  if(hit(L,10)){
   ++F;
   cout<<id;for(int q:L)cout<<" "<<q;cout<<"\n";
  }
 }
 cerr<<"exact actual simultaneous raw rank source covers "<<C<<" possible with 10 "<<F<<" intersections "<<cache.size()<<" search nodes "<<vis<<" unweighted maxima";
 for(auto [a,b]:m)cerr<<" "<<a<<":"<<b;
 cerr<<"\n";
}
