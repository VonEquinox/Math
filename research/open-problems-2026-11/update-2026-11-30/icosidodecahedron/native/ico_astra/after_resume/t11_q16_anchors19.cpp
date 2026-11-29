#include <array>
#include <iostream>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <unordered_map>
#include <cassert>
using namespace std;using U=uint64_t;using Q=__uint128_t;
Q read(){
 U a,b;cin>>a>>b;return Q(a)|(Q(b)<<64);
}
struct H{size_t operator()(Q v)const{return U(v)^(U(v>>64)*0x9e3779b97f4a7c15ULL);}};
int pc(Q a){return __builtin_popcountll(U(a))+__builtin_popcountll(U(a>>64));}
Q marks;
vector<Q> v;vector<int> E[84];
unordered_map<Q,int,H> memo;
long long calls=0;
bool go(Q Q0,int n){
 if(!Q0)return true;
 if(!n)return false;
 int d=pc(Q0&marks);if(d>n)return false;
 auto p=memo.find(Q0);if(p!=memo.end()&&p->second>=n)return false;
 ++calls;int best=1000;vector<int>c;
 for(int x=0;x<84;x++)if(Q0>>x&1){
  vector<int> u;
  for(int i:E[x])if(d<n||pc(Q0&marks&v[i]))u.push_back(i);
  if(u.empty()){memo[Q0]=n;return false;}
  if(u.size()<best){best=u.size();c=move(u);if(best==1)break;}
 }
 sort(c.begin(),c.end(),[&](int i,int j){return pc(Q0&v[i])>pc(Q0&v[j]);});
 for(int i:c)if(go(Q0&~v[i],n-1))return true;
 memo[Q0]=n;return false;
}
int main(){
 marks=read();int n;cin>>n;v.resize(n);
 for(int i=0;i<n;i++){v[i]=read();assert(pc(v[i]&marks)<=1);for(int j=0;j<84;j++)if(v[i]>>j&1)E[j].push_back(i);}
 int t,k,yes=0;cin>>t>>k;
 while(t--){
  U a;cin>>a;Q p=read();
  bool y=go(p,k);yes+=y;
  if(y)cout<<a<<"\n";
 }
 cerr<<"legal pinned triples "<<yes<<" visits "<<calls<<" failmemo "<<memo.size()<<"\n";
}
