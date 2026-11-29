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

#include "small_joint43.hpp"

int main(){
 mt19937 rng(924735);long long nn=0,tr=0,rtg=0,ng=0,force=0,cores=0,excluded=0,tw=0,marks=0;
 for(int tt=0;tt<140000;tt++){
  P=4+rng()%6;Q=4+rng()%6;int h=tt%3?2+rng()%(P-1):P;int a[12][12]{},val[200]{};
  R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);
  int pct=37+rng()%51,pp=32+rng()%52;smalljoint43::Mask All=0;
  for(int i=0;i<P;i++)for(int j=0;j<Q;j++){
    int x=rng()%100<pct?(rng()%100<pp?1+rng()%13:0):-1;a[i][j]=x;val[i*Q+j]=x>0;
    if(x>=0){d[i]++;e[j]++;All|=smalljoint43::bit(i*Q+j);if(i<h)R[i]|=1<<j,C[j]|=1<<i;}
  }
  bool really=true;int good=0,pos=0;
  for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(a[i][j]>0){
   bool bad=false;for(int t=0;t<P;t++)if(t!=i&&a[t][j]>0)for(int b=0;b<Q;b++)if(b!=j&&a[i][b]>0&&a[t][b]>=0&&a[t][j]*a[i][b]>a[i][j]*a[t][b])bad=true;
   if(!bad){good++;if(d[i]+e[j]>=9)really=false;}pos++;
  }
  if(smalljoint43::twogood(All,smalljoint43::pop(All))){tw++;assert(good>=min(pos,2));}
  bool allfix=h==P&&tt%2==0;UF f;bool change=false;
  if(allfix){for(int i=0;i<h;i++)for(int j=0;j<Q;j++)if(a[i][j]>=0)assert(tight43::force(f,i*Q+j,P*Q,val[i*Q+j],change));}
  else{int picks=rng()%(h*Q+1);for(int k=0;k<picks;k++){int x=rng()%(h*Q+1),y=rng()%(h*Q+1);if(x==h*Q)x=P*Q;if(y==h*Q)y=P*Q;
   if((x!=P*Q&&a[x/Q][x%Q]<0)||(y!=P*Q&&a[y/Q][y%Q]<0))continue;assert(tight43::force(f,x,y,val[x]^val[y],change));}}
  int kk=0,gg=0;bool result=smalljoint43::run(h,f,kk,gg);excluded+=!result;force+=kk;cores+=gg;
  if(really){tr++;assert(result);for(int k=0;k<=P*Q;k++){auto z=f.root(k);assert((val[k]^val[z.first])==z.second);}}nn++;
 }
 printf("PASS complete signed numeric instances %lld; no good qualified pivot %lld all retained; numerical instances satisfying two-good class %lld (each >=min(2,positives)); actual closures %lld inferences %lld shape-prefix exclusions %lld\n",nn,tr,tw,cores,force,excluded);
}
