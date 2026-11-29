#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std; int P,Q; vector<int>d,e,R,C;int bc(int x){return __builtin_popcount((unsigned)x);}
#include "private_fan_source_window43.hpp"
int main(){mt19937 r(7755);int trials=0,pre=0,two=0;
 for(int k=0;k<50000;k++){int n=9,m=9+r()%2,dd=4+r()%4,s=2+r()%(dd-2),f=1+r()%2;vector<int>V(n);if(dd-s<1)continue;V[0]=3;
  for(int i=1;i<=s;i++){V[i]=1|4|8;if(i>f){for(int c=4;c<m;c++)if(r()%3==0)V[i]|=1<<c;if(bc(V[i])<=3)V[i]|=1<<(4+r()%(m-4));}}
  for(int i=s+1;i<dd;i++){V[i]=3;for(int c=2;c<m;c++)if(r()%2)V[i]|=1<<c;}
  for(int i=dd;i<n;i++){V[i]=4;if(f==2)V[i]|=8;for(int c=1;c<m;c++)if(r()%2)V[i]|=1<<c;}
  // A second, non-privileged donor must contain at least one nonleaf as well. This follows in a genuine irreducible matrix from intersecting a second column at the center.
  bool bnon=false;for(int i=0;i<n;i++)if((i==0||i>s)&&(V[i]&8))bnon=true;if(!bnon)continue;
  bool bad=false;for(int j=0;j<m;j++){int ct=0;for(int i=0;i<n;i++)ct+=(V[i]>>j&1);if(ct>7)bad=true;}if(bad)continue;
  trials++;two+=f==2;vector<int>rp(n),cp(m);iota(rp.begin(),rp.end(),0);iota(cp.begin(),cp.end(),0);shuffle(rp.begin(),rp.end(),r);shuffle(cp.begin(),cp.end(),r);int ta=find(cp.begin(),cp.end(),0)-cp.begin(),center=find(rp.begin(),rp.end(),0)-rp.begin();int sfull=0;for(int i=0;i<n;i++)if(rp[i]>=1&&rp[i]<=s)sfull|=1<<i;
  for(int tr=0;tr<2;tr++){P=tr?m:n;Q=tr?n:m;R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(V[rp[i]]>>cp[j]&1){int a=tr?j:i,b=tr?i:j;R[a]|=1<<b;d[a]++;e[b]++;}
   for(int h=1;h<=P;h++){for(int j=0;j<Q;j++)C[j]|=(R[h-1]>>j&1)<<(h-1);int done=tr?0:(1<<h)-1;if(tr)for(int j=0;j<Q;j++)if(bc(C[j])==e[j])done|=1<<j;
    if(tr?h<=ta:h<=center)continue;int subset=tr?sfull:(sfull&done);if(bc(subset)<2)continue;
    do{if(bc(subset)>=2){assert(fan3win43::center(h,tr,tr?Q:h,tr?P:Q,done,tr?C.data():R.data(),ta,subset));pre++;}subset&=subset-1;}while(subset);
   }
  }
 }assert(trials>1000&&two>500&&pre>20000);cout<<"PASS "<<trials<<" complete designated-pivot/marked-positive geometries, "<<two<<" two three-leaves, "<<pre<<" true shuffled partial centered-neighbor hypotheses in both orientations.\n";}
