#include <iostream>
#include <cassert>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
using namespace std;int P,Q;vector<int>R,C,d,e;int bc(int x){return __builtin_popcount(x);}
#include "suffix43_exact3.hpp"
int main(){mt19937 rng(573);
 long long tested=0,feas=0,inf=0,unk=0,prunes=0;
 for(int k=0;k<12000;k++){P=6+rng()%4;Q=5+rng()%4;int l=2+rng()%2,h=P-l,F=(1<<Q)-1;R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);
  for(int i=0;i<h;i++){for(int j=0;j<Q;j++)if(rng()%2){R[i]|=1<<j;C[j]|=1<<i;e[j]++;}d[i]=bc(R[i]);}
  vector<int>rr(Q);for(int j=0;j<Q;j++){rr[j]=rng()%(l+1);e[j]+=rr[j];}
  int t=0;for(int j=0;j<Q;j++){int mask;do{mask=rng()%(1<<l);}while(bc(mask)!=rr[j]);for(int s=0;s<l;s++)if(mask>>s&1)d[h+s]++;}if(*min_element(d.begin()+h,d.end())==0)continue;
  auto brute=[&](auto self,int s)->bool{if(s==l){for(int j=0;j<Q;j++){if(bc(C[j])!=e[j])return false;for(int k=0;k<j;k++)if(!(C[j]&C[k]))return false;}return true;}
   for(int m=1;m<=F;m++)if(bc(m)==d[h+s]){bool ok=true;for(int i=0;i<h+s;i++)if(!(R[i]&m))ok=false;for(int j=0;j<Q;j++){int z=e[j]-bc(C[j])-(m>>j&1);if(z<0||z>l-s-1)ok=false;}if(!ok)continue;
    R[h+s]=m;for(int j=0;j<Q;j++)if(m>>j&1)C[j]|=1<<(h+s);bool found=self(self,s+1);for(int j=0;j<Q;j++)if(m>>j&1)C[j]^=1<<(h+s);if(found)return true;}return false;};
  bool exact=brute(brute,0);auto before=suffix3::lim;bool v=suffix3::test(h);if(!v){assert(!exact);prunes++;}if(v!=exact){assert(suffix3::lim>before);unk++;}tested++;(exact?feas:inf)++;
 }cout<<"PASS "<<tested<<" independent exact decisions "<<feas<<" feasible / "<<inf<<" infeasible; native false "<<prunes<<" cap-open mismatches "<<unk<<'\n';}
