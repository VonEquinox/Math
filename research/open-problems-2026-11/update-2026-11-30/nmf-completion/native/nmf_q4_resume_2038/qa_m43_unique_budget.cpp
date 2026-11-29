#include <algorithm>
#include <cassert>
#include <iostream>
#include <queue>
#include <random>
#include <vector>
using namespace std;using B=__uint128_t;
int P,Q,suff[17][17];vector<int>d,e,R,C;B pairIncident[16],need;vector<B>cover;vector<vector<vector<int>>> SUBMASK;
int bc(int x){return __builtin_popcount(x);}int count128(B b){return __builtin_popcountll((uint64_t)b)+__builtin_popcountll((uint64_t)(b>>64));}
#include "unique_pair_cover_budget.hpp"
int main(){mt19937 gen(270529);
 for(auto [p,q]:vector<pair<int,int>>{{9,9},{10,9},{9,10},{10,10},{10,11},{11,11}}){
  P=p;Q=q;int F=(1<<q)-1;cover.assign(F+1,0);SUBMASK.assign(F+1,vector<vector<int>>(q+1));for(int x=0;x<=F;x++){int a=0;for(int j=0;j<q;j++)for(int l=0;l<j;l++,a++)if((x>>j&1)&&(x>>l&1))cover[x]|=B(1)<<a;int y=x;while(1){SUBMASK[x][bc(y)].push_back(y);if(!y)break;y=(y-1)&x;}}need=cover[F];for(int j=0;j<q;j++)pairIncident[j]=need^cover[F^(1<<j)];
  long long all=0,enough=0,pos=0,neg=0,fail=0;R.resize(p);C.resize(q);d.resize(p);e.resize(q);for(int trial=0;trial<12000;trial++){
   fill(e.begin(),e.end(),0);int pair[16][16]={};for(int i=0;i<p;i++){int k=3+gen()%5;auto&u=SUBMASK[F][k];R[i]=u[gen()%u.size()];d[i]=bc(R[i]);for(int a=0;a<q;a++)if(R[i]>>a&1){e[a]++;for(int b=0;b<a;b++)if(R[i]>>b&1)pair[a][b]++;}}
   bool full=true,qualified=true;for(int a=0;a<q;a++)for(int b=0;b<a;b++)full &=pair[a][b]>0;if(!full)continue;enough++;
   // Independent minimum-cover check: exhaustive masks on all q named vertices, not native options.
   for(int i=0;i<p;i++){bool found=false;for(int mask=0;mask<=F&&!found;mask++)if(bc(mask)==q-8){bool ok=true;for(int a=0;a<q&&ok;a++)if((R[i]>>a&1)&&!(mask>>a&1))for(int b=0;b<a;b++)if((R[i]>>b&1)&&!(mask>>b&1)&&pair[a][b]==1){ok=false;break;}found |=ok;}qualified &=found;}
   for(int h=p-4;h<p;h++){fill(C.begin(),C.end(),0);B seen=0;for(int i=0;i<h;i++){seen|=cover[R[i]];for(int j=0;j<q;j++)if(R[i]>>j&1)C[j]|=1<<i;}vector<int> deg(d.begin()+h,d.end());sort(deg.rbegin(),deg.rend());suff[h][0]=0;for(int t=0;t<p-h;t++)suff[h][t+1]=suff[h][t]+deg[t]-1;
    bool got=uniqueCap::run(h,seen,need^seen,count128(need^seen));all++; if(qualified){assert(got);pos++;}else{if(got)neg++;else fail++;}
   }
  }assert(pos);cout<<p<<" "<<q<<" checked "<<all<<" prefixes from "<<enough<<" all-pair full incidence matrices; accepts all "<<pos<<" prefixes of qualifying completions, rejects "<<fail<<" (other "<<neg<<" allowed false positives)\n";
 }cout<<"PASS random true-prefix implication; calls,nontrivial,prunes "<<uniqueCap::call<<" "<<uniqueCap::nontriv<<" "<<uniqueCap::hit<<'\n';}
