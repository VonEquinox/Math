#include "t11_active_exact.hpp"
#include <array>
#include <numeric>
#include <map>
#include <set>
#include <unordered_map>
using namespace std;using U=uint64_t;
const int axes[3][2]={{1,2},{0,2},{0,1}};
B SR[30],PR[30],NR[30];
vector<B>F,Node;vector<int>Sz;
vector<vector<int>>Per;
struct Mode{int n,m;};
struct Chart{int id,a[3],b[3],z;vector<Mode>P[3];};
vector<Chart>C;
unordered_map<B,B>cache;
B restrictm(B r,B n){
 B a;
 do{
  a=r;
  for(B t=ALL30^n;t;t&=t-1){
   int j=__builtin_ctz(t);if(!(r&PR[j]))r&=~NR[j];if(!(r&NR[j]))r&=~PR[j];
  }
 }while(a!=r);
 return r;
}
B compat(B m){
 auto a=cache.find(m);if(a!=cache.end())return a->second;
 B o=0;
 for(int j=0;j<30;j++){B r=restrictm(SR[j],m);if(active(r,m))o|=1u<<j;}
 return cache[m]=o;
}
B mm(B j){B o=0;for(;j;j&=j-1){auto [a,b]=K6[__builtin_ctz(j)];o|=(1u<<a)|(1u<<b);}return o;}
long long seen=0,kept=0,windows=0,C0[100],C1[100];
bool retains(const Chart&c,const array<B,3>&a,const array<B,3>&u,const array<B,3>&v){
 if(c.z&&__builtin_popcount(compat(a[0]|a[1]|a[2])&~(a[0]|a[1]|a[2]))<2)return false;
 for(int i=0;i<3;i++){
  if(c.a[i]&&__builtin_popcount(u[i]&~a[i])<2)return false;
  if(c.b[i]&&__builtin_popcount(v[i]&~(a[axes[i][0]]|a[axes[i][1]]))<2)return false;
 }
 for(int i=0;i<3;i++){
  int x=axes[i][0],y=axes[i][1],k=__builtin_popcount(a[i]);int low=(k==5?4:k);
  array<bool,8> demand={};
  for(B w=a[i];w;w&=w-1){
   B r=w&-w;int z=bool(u[x]&r)+2*bool(u[y]&r)+4*bool(v[i]&r);
   if(!z)return false;
   demand[z]=true;
  }
  bool ok=false;
  for(auto [n,m]:c.P[i]){
   if(n<low)continue;
   bool keep=true;
   for(int i=1;i<8;i++)if(demand[i]){
    bool any=false;
    for(int j=i;j;j=(j-1)&i)if(m>>j&1)any=true;
    if(!any){keep=false;break;}
   }
   if(keep){ok=true;break;}
  }
  if(!ok)return false;
 }
 return true;
}
int main(){
 setup();
 for(int i=0;i<30;i++)for(int j=0;j<32;j++){
  if(AA[i][j]>0)PR[i]|=1u<<j;
  if(AA[i][j]<0)NR[i]|=1u<<j;
 }
 for(auto &s:SR)cin>>s;
 int n,o;cin>>n;F.resize(n);Sz.resize(n);Node.resize(n);
 for(int i=0;i<n;i++){cin>>F[i];Sz[i]=__builtin_popcount(F[i]);Node[i]=mm(F[i]);}
 cin>>o;
 Per.assign(n,vector<int>(o));
 for(auto &p:Per)for(auto&i:p)cin>>i;
 int z;cin>>z;C.resize(z);
 for(auto &c:C){cin>>c.id;for(int&n:c.a)cin>>n;for(int&n:c.b)cin>>n;cin>>c.z;for(auto&r:c.P){int n;cin>>n;r.resize(n);for(auto &m:r)cin>>m.n>>m.m;}}
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  if(F[i]&F[j])continue;
  for(int k=j+1;k<n;k++){
   if(Sz[i]+Sz[j]+Sz[k]<11||(F[k]&(F[i]|F[j]))||(Node[i]|Node[j]|Node[k])!=63)continue;
   ++windows;array<int,3>key={i,j,k};bool rep=true;
   for(int g=0;g<o;g++){
    array<int,3>t={Per[i][g],Per[j][g],Per[k][g]};sort(t.begin(),t.end());
    if(t<key){rep=false;break;}
   }
   if(!rep)continue;
   ++seen;
   do{
    array<B,3>a={F[key[0]],F[key[1]],F[key[2]]},u,v;
    for(int h=0;h<3;h++){u[h]=compat(a[h]);v[h]=compat(a[axes[h][0]]|a[axes[h][1]]);}
    for(auto &c:C){
     ++C0[c.id];
     if(!retains(c,a,u,v))continue;
     ++C1[c.id];++kept;cout<<c.id<<" "<<a[0]<<" "<<a[1]<<" "<<a[2]<<"\n";
    }
   }while(next_permutation(key.begin(),key.end()));
  }
 }
 int nleft=0;
 for(auto &c:C){cerr<<c.id<<" raw true placements "<<C1[c.id]<<"/"<<C0[c.id]<<"\n";nleft+=C1[c.id]>0;}
 cerr<<"all raw triples before symmetry "<<windows<<" exact H3 "<<seen<<" slot-sign live "<<kept<<" remaining chart types "<<nleft<<" cached physical source masks "<<cache.size()<<"\n";
}
