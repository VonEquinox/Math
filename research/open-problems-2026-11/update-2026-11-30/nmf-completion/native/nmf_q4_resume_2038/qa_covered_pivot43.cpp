#include <algorithm>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <random>
#include <utility>
#include <vector>
using namespace std;
int P,Q;vector<int>R,C,d,e;int bc(unsigned m){return __builtin_popcount(m);}
struct UF{int p[200],v[200]={};UF(){iota(p,p+200,0);}pair<int,int>root(int x){int q=0;while(x!=p[x])q^=v[x],x=p[x];return{x,q};}};
namespace tight43{inline bool force(UF&f,int a,int b,int w,bool&change){auto [x,p]=f.root(a);auto[y,q]=f.root(b);if(x==y)return(p^q)==w;f.p[x]=y;f.v[x]=w^p^q;change=true;return true;}}
#include "pivot_witness43.hpp"
#include "covered_pivot43.hpp"

int main(){
 mt19937 rng(825634);long long ng=0,ns=0,pr=0,inf=0,fullcases=0,covered=0;
 for(int tt=0;tt<120000;tt++){
  P=5+rng()%5;Q=5+rng()%5;int h=tt%3?2+rng()%(P-1):P;int a[12][12]{},val[200]{};
  R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);
  int pct=38+rng()%49,pp=32+rng()%45;
  for(int i=0;i<P;i++)for(int j=0;j<Q;j++){
    int x=rng()%100<pct?(rng()%100<pp?1:0):-1;a[i][j]=x;val[i*Q+j]=x>0;
    if(x>=0){d[i]++;e[j]++;if(i<h)R[i]|=1<<j,C[j]|=1<<i;}
  }
  bool really=true;for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(a[i][j]<0&&d[i]+e[j]>=9){
   int base=d[i]+e[j];for(int side=0;side<2;side++)for(int s=0;s<(side?Q:P);s++){
    if(side?s==j:s==i)continue;int add=side?e[s]-(a[i][s]>=0):d[s]-(a[s][j]>=0);if(base+add<16)continue;
    bool good=false;for(int t=0;t<P;t++)for(int b=0;b<Q;b++)if((side?b:t)!=s&&a[t][j]>0&&a[i][b]>0&&a[t][b]==0)good=true;
    if(!good){covered++;really=false;}
   }}
  bool allfix=h==P&&tt%2==0;UF f;bool change=false;
  if(allfix){for(int i=0;i<h;i++)for(int j=0;j<Q;j++)if(a[i][j]>=0)assert(tight43::force(f,i*Q+j,P*Q,val[i*Q+j],change));fullcases++;}
  else{int picks=rng()%(h*Q+1);for(int k=0;k<picks;k++){int x=rng()%(h*Q+1),y=rng()%(h*Q+1);if(x==h*Q)x=P*Q;if(y==h*Q)y=P*Q;
   if((x!=P*Q&&a[x/Q][x%Q]<0)||(y!=P*Q&&a[y/Q][y%Q]<0))continue;assert(tight43::force(f,x,y,val[x]^val[y],change));}}
  int kk=0;bool result=covered43::run(h,f,kk);pr+=!result;inf+=kk;
  if(allfix)assert(really==result);
  if(really){ng++;assert(result);for(int k=0;k<=P*Q;k++){auto z=f.root(k);assert((val[k]^val[z.first])==z.second);}}ns++;
 }
 printf("PASS full signed completions %lld; truly every star-then-pivot blocked %lld (no exclusions, all inferred parities true); complete fixed-sign iff %lld; direct two-star covers %lld; actual prefix rejections %lld extra sign inferences %lld\n",ns,ng,fullcases,covered,pr,inf);
}
