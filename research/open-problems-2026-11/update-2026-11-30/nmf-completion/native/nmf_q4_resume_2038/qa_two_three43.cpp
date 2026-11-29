#include <algorithm>
#include <vector>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <functional>
using namespace std;
int P,Q;vector<int>R,C,d,e;int bc(int x){return __builtin_popcount((unsigned)x);}
#include "thin_three_joint43.hpp"
int main(){mt19937 rr(224188);int good=0,sub=0, special=0;for(int t=0;t<200000;t++){
 int n=9,m=9+rr()%2;vector<int> V(n);V[0]=3;int need[9]{};for(int i=1;i<9;i++){
  int s=1+rr()%3;V[i]=s;need[i]=s==1?0:s==2?1:2;for(int j=2;j<m;j++)if(rr()%100<57)V[i]|=1<<j;}
 bool pass=true;for(int i=1;i<n;i++)for(int k=1;k<i;k++){int q=need[i]==1&&need[k]==1?2:need[i]==2&&need[k]==2?0:1;if(bc(V[i]&V[k]&~3)<q)pass=false;}
 int X=0,Y=0,I=0,I3=0,Y3=0,X3=0;for(int i=1;i<9;i++){if(bc(V[i])<3)pass=false;int t=V[i]&3;if(t==1)X|=1<<i;else if(t==2)Y|=1<<i;else I|=1<<i;if(bc(V[i])==3){if(t==1)X3++;else if(t==2)Y3|=1<<i;else I3|=1<<i;}}if(bc(X)<2||bc(Y)<2)pass=false;if(!pass)continue;
 int cs[12]{};for(int j=0;j<m;j++)for(int i=0;i<n;i++)if(V[i]>>j&1)cs[j]|=1<<i;
 std::vector<std::vector<int>> choices;for(int i=1;i<n;i++)if(Y3>>i&1){std::vector<int>cand;for(int j=2;j<m;j++)if(V[i]>>j&1){if((cs[j]&Y)!=Y||!(cs[j]&~Y))pass=false;if((cs[j]&(X|Y))==(X|Y))cand.push_back(j);}choices.push_back(cand);}
 if(choices.size()>2)pass=false;else if(!choices.empty()){bool one=false;for(int j:choices[0])if(choices.size()==1)one=true;else for(int k:choices[1])if(j!=k)one=true;pass=pass&&one;}
 int fixes=0;for(int i=1;i<n;i++)if(I3>>i&1){int j=__builtin_ctz(V[i]&~3);if((cs[j]&Y)!=Y){if((cs[j]&X)!=X||X3>1)pass=false;fixes++;}}if(fixes>1)pass=false;
 if(!pass)continue;++good;if(I3||Y3)special++;
 // Every genuine complete incidence meeting the named geometric quotas must pass each bound under its TRUE orientation, independent of unrelated zeros/values.
 vector<int> rows(n),cols(m);iota(rows.begin(),rows.end(),0);iota(cols.begin(),cols.end(),0);shuffle(rows.begin(),rows.end(),rr);shuffle(cols.begin(),cols.end(),rr);
 for(int tr=0;tr<2;tr++){P=tr?m:n;Q=tr?n:m;vector<int>full(P);int ai,bi,tidx;for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(V[rows[i]]>>cols[j]&1)full[tr?j:i]|=1<<(tr?i:j);
  for(int i=0;i<n;i++)if(!rows[i])tidx=i;for(int j=0;j<m;j++){if(cols[j]==0)ai=j;if(cols[j]==1)bi=j;}
  d.resize(P);e.assign(Q,0);for(int i=0;i<P;i++){d[i]=bc(full[i]);for(int j=0;j<Q;j++)e[j]+=full[i]>>j&1;}
  C.assign(Q,0);R=full;for(int h=1;h<P;h++){for(int j=0;j<Q;j++)C[j]|=((full[h-1]>>j)&1)<<(h-1);
   if(!tr&&h>tidx){assert(thin3x43::left(h,1<<ai,1<<bi));sub++;}
   if(tr&&h>std::max(ai,bi)){assert(thin3x43::right(h,tidx,ai,bi));sub++;}
  }
 }}
 assert(good>500&&special>100);cout<<"PASS "<<good<<" independent genuine full arm-cover geometries including 9x10; "<<special<<" three-involved; "<<sub<<" true-orientation shuffled prefixes pass all joint future/column caps.\n";}
