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
#include "thin_residual_pressure43.hpp"
int main(){mt19937 rr(224188);int good=0,sub=0;for(int t=0;t<35000;t++){
 int n=9,m=9+rr()%2;vector<int> V(n);V[0]=3;int need[9]{};for(int i=1;i<9;i++){
  int s=1+rr()%3;V[i]=s;need[i]=s==1?0:s==2?1:2;for(int j=2;j<m;j++)if(rr()%100<57)V[i]|=1<<j;}
 bool pass=true;for(int i=1;i<n;i++)for(int k=1;k<i;k++){int q=need[i]==1&&need[k]==1?2:need[i]==2&&need[k]==2?0:1;if(bc(V[i]&V[k]&~3)<q)pass=false;}
 if(!pass)continue;++good;
 // Every genuine complete incidence meeting the named geometric quotas must pass each bound under its TRUE orientation, independent of unrelated zeros/values.
 vector<int> rows(n),cols(m);iota(rows.begin(),rows.end(),0);iota(cols.begin(),cols.end(),0);shuffle(rows.begin(),rows.end(),rr);shuffle(cols.begin(),cols.end(),rr);
 for(int tr=0;tr<2;tr++){P=tr?m:n;Q=tr?n:m;vector<int>full(P);int ai,bi,tidx;for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(V[rows[i]]>>cols[j]&1)full[tr?j:i]|=1<<(tr?i:j);
  for(int i=0;i<n;i++)if(!rows[i])tidx=i;for(int j=0;j<m;j++){if(cols[j]==0)ai=j;if(cols[j]==1)bi=j;}
  d.resize(P);e.assign(Q,0);for(int i=0;i<P;i++){d[i]=bc(full[i]);for(int j=0;j<Q;j++)e[j]+=full[i]>>j&1;}
  C.assign(Q,0);R=full;for(int h=1;h<P;h++){for(int j=0;j<Q;j++)C[j]|=((full[h-1]>>j)&1)<<(h-1);
   if(!tr&&h>tidx){assert(thinpress43::left(h,(1<<ai)|(1<<bi),1<<ai));sub++;}
   if(tr&&h>std::max(ai,bi)){assert(thinpress43::right(h,tidx,ai,bi));sub++;}
  }
 }}
 assert(good>500);cout<<"PASS "<<good<<" independent genuine full arm-cover geometries including 9x10; "<<sub<<" true-orientation shuffled prefixes pass all joint future/column caps.\n";}
