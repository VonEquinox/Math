#include <algorithm>
#include <vector>
#include <array>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <random>
using namespace std;int P,Q;vector<int>R,C,d,e;int bc(int x){return __builtin_popcount((unsigned)x);}
#include "sign_mark_family43.hpp"
int main(){
 mt19937 rr(124939);int samples=0,truth=0,sub=0,nt=0;
 for(int t=0;t<45000;t++){
  // Construct arbitrary labelled partial rows and known rational data first, then filter by the literal two-way hard-witness and actual anchor-inequality conditions. This is independent of the multivariate bitset-domain search.
  int n=4+rr()%5,m=7+rr()%4;vector<int> V(n),p(n),mk(n);int v[10][12]{},un[10]{};
  for(int i=0;i<n;i++){int d=3+rr()%2;while(bc(V[i])<d)V[i]|=1<<(rr()%m);for(int a=0;a<m;a++)if(V[i]>>a&1){v[i][a]=rr()%4;p[i]|=int(v[i][a]>0)<<a;} }
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){int q=V[i]&V[j];if(bc(q)==1)un[i]|=q,un[j]|=q;}
  bool ok=true;for(int i=0;i<n;i++){for(int a=0;a<m;a++)if(p[i]>>a&1&&!(p[i]&un[i]&~(1<<a))){
   bool good=true;for(int j=0;j<n;j++)if(j!=i){
    if(!(V[j]>>a&1)){bool found=0;for(int b=0;b<m;b++)found|=(V[i]>>b&1)&&v[i][b]==0&&v[j][b]>0;good&=found;}
    else if(v[j][a]>0){bool found=0;for(int b=0;b<m;b++)if(b!=a&&(V[i]>>b&1)&&v[j][b]>0)found=true;good&=found;}
   }if(good)mk[i]|=1<<a;
  }if(!mk[i]||p[i]==V[i])ok=false;}
  if(!ok)continue;
  // Actual real numbers certify strict two-sided comparison whenever both marks anchored. Keep datum only if every possibly common anchored mark admits the necessary crossing.
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int a=0;a<m;a++)if(mk[i]&mk[j]&un[i]&un[j]&(1<<a)){
   bool a0=0,b0=0;for(int b=0;b<m;b++)if(b!=a&&(V[i]&V[j]&(1<<b))){int z=v[i][a]*v[j][b]-v[j][a]*v[i][b];a0|=z>0;b0|=z<0;}if(!a0||!b0)ok=false;}
  if(!ok)continue;truth++;int g=0;for(auto w:V)g+=bc(w)==3;if(g>=2)nt++;
  for(int rep=0;rep<5;rep++){int mask=(1<<n)-1;if(rep)mask&=rr();if(bc(mask)<4)continue;assert(markdomain43::local(V,mask));sub++;}
 }
 // Dedicated reproducible strong positives: antichain one-positive anchor row patterns are the partial match+orientation triangular classical family; use 4-6 alternating rows in small complete 3-coordinate blocks too.
 // Plant independently valid labelled triangular orientations; arbitrary transitive and cyclic tournaments, with optional extra zeros. The owner mark at diagonal is positive, other listed entries zero. Every pair is forced incompatible by orientation, so the literal known witness conditions hold without rejection sampling.
 int planted=0,plthin=0;for(int T=0;T<5500;T++){int n=4+rr()%5;vector<int>R(n);for(int i=0;i<n;i++)R[i]=1<<i;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){int a=i,b=j;if(rr()&1)swap(a,b);R[a]|=1<<b;if(rr()%12==0)R[b]|=1<<a;}
 bool legal=true;int c=0;for(int x:R){if(bc(x)<2||bc(x)>7)legal=false;if(bc(x)==3)c++;}if(!legal)continue;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++)assert((R[i]&(1<<j))||(R[j]&(1<<i)));
 for(int h=0;h<3;h++){int mask=(1<<n)-1;if(h)mask&=rr();if(bc(mask)<4)continue;assert(markdomain43::local(R,mask));}planted++;if(c>=2)plthin++;
 }assert(planted>2000&&plthin>1000);cerr<<"tournament planted "<<planted<<" thin-pairs "<<plthin<<"\n";
 vector<int>V={7,7,7,7};assert(markdomain43::local(V,15));cerr<<"count "<<truth<<" thin-pair "<<nt<<" sub "<<sub<<" probes "<<markdomain43::probes<<"\n";assert(truth>=10&&nt>=8);cout<<"PASS independent actual hard-marker data vs every tested labelled subfamily\n";
}
