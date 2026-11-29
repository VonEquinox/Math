#include <cstdio>
#include <vector>
#include <numeric>
#include <cassert>
#include <utility>
#include <random>
#include <algorithm>
using namespace std;
int P,Q;vector<int>R,C,d,e;int bc(int x){return __builtin_popcount(x);}
struct UF{int p[200],v[200]={};UF(){iota(p,p+200,0);}pair<int,int>root(int x){int b=0;while(x!=p[x]){b^=v[x];x=p[x];}return{x,b};}bool unequal(int x,int y){auto [a,b]=root(x);auto[c,d]=root(y);if(a==c)return (b^d)==1;p[a]=c;v[a]=1^b^d;return true;}};
#include "tight_sign43.hpp"
int main(){mt19937 rd(3512);long long cases=0,valuation=0,ex=0,unst=0,reduced=0;
 for(int n=2;n<=5;n++)for(int it=0;it<7500;it++){
  UF f;int z=2*n;int k=rd()%(2*n+2);bool ch=false;
  for(int q=0;q<k;q++){int a=rd()%(z+1),b=rd()%(z+1);auto x=f.root(a),y=f.root(b);if(x.first!=y.first){bool w=rd()&1;assert(tight43::force(f,a,b,w,ch));}}
  UF old=f;int L[6],T[6];for(int i=0;i<n;i++)L[i]=2*i,T[i]=2*i+1;
  bool change=false;bool good=tight43::filter(f,L,T,n,z,change);bool exists=false,notPrune=false;
  auto agrees=[&](UF&s,int mask){for(int i=0;i<=z;i++){auto a=s.root(i);if(((mask>>i^mask>>a.first)&1)!=a.second)return false;}return true;};
  for(int mask=0;mask<(1<<z);mask++){valuation++;if(!agrees(old,mask))continue;bool mis=false;int pp=0;
   for(int j=0;j<n;j++){int a=mask>>L[j]&1,b=mask>>T[j]&1;mis|=a!=b;pp+=a&&b;}
   if(mis||pp>=2){exists=true;ex++;assert(good&&agrees(f,mask));}else notPrune|=!agrees(f,mask);
  }
  if(!good){assert(!exists);unst++;}if(change)reduced++;cases++;
 }
 printf("PASS complete local sign valuations (zero fixed), systems %lld raw %lld surviving %lld impossible %lld propagated %lld\n",cases,valuation,ex,unst,reduced);
}
