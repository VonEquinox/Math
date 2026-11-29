// Native 3.5.3.5 star consistency with true facet subsets only. Source labels allowed 11. Any additional source circuit not assigned an independent native image remains unconstrained. Purely integer, no incumbent/timeout; user limits highest tested source size explicitly.
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <map>
#include <cstdint>
#include <cassert>
#include <cstdlib>
#include <utility>
#include <string>
using namespace std;using M=uint64_t;int pc(M q){return __builtin_popcountll(q);}int lo(M q){return __builtin_ctzll(q);}
struct Ct{long long n=0,open=0;};
bool ok(vector<M> S,M X,M sh){
 sort(S.begin(),S.end());S.erase(unique(S.begin(),S.end()),S.end());int N=S.size();vector<char>on(N,1),need(N);M strongOnly=0,weakOnly=0;vector<int>sz;for(M z:S)sz.push_back(pc(z));vector<vector<int>> TT(64),PP(64);
 for(int i=0;i<N;i++)for(M m=S[i];m;m&=m-1)(sz[i]==3?TT:PP)[lo(m)].push_back(i);
 auto cross=[&](int i,int j){int a=pc(S[i]&S[j]);return i==j|| (sz[i]==sz[j]?a<=1:(a==0||a==2));};
 for(;;){int nL[2]{},nH[2]{};bool changed=0;for(int i=0;i<N;i++)if(on[i]){int j=sz[i]==5;nL[j]+=need[i];nH[j]++;}if(nH[0]<20||nH[1]<11||nL[0]>20||nL[1]>11)return false;
  for(int i=0;i<N;i++)if(on[i]){int s=sz[i]==5;if(nH[s]==(s?11:20)&&!need[i])changed=need[i]=1; if(nL[s]==(s?11:20)&&!need[i]){on[i]=0;changed=1;}}
  for(int i=0;i<N;i++)if(on[i]&&need[i])for(int j=0;j<N;j++)if(on[j]&&!cross(i,j)){if(need[j])return false;on[j]=0;changed=1;}
  M maybeStrong=0,maybeWeak=0;for(M p=X;p;p&=p-1){int v=lo(p);M bv=1ull<<v;vector<int> t,ts,u,us;
   for(int e:TT[v])if(on[e]){t.push_back(e);if(need[e])ts.push_back(e);}
   for(int e:PP[v])if(on[e]){u.push_back(e);if(need[e])us.push_back(e);}
   if(t.size()<2||u.size()<1||ts.size()>2||us.size()>2)return false;
   vector<int>hits(N,0);int cases=0,strong=0,weak=0;
   for(int a=0;a<t.size();a++)for(int b=0;b<a;b++){int i=t[a],j=t[b];if((S[i]&S[j])!=bv||int(need[i])+need[j]!=ts.size())continue;
    vector<int>up;for(int g:u)if(pc(S[g]&S[i])==2&&pc(S[g]&S[j])==2)up.push_back(g);
    if(!(strongOnly&bv))for(int g:up){if(int(need[g])!=us.size())continue;cases++;weak++;hits[i]++;hits[j]++;hits[g]++;}
    if(!(weakOnly&bv))for(int d=0;d<up.size();d++)for(int e=0;e<d;e++){int g=up[d],f=up[e];if((S[g]&S[f])!=bv||int(need[g])+need[f]!=us.size())continue;cases++;strong++;hits[i]++;hits[j]++;hits[g]++;hits[f]++;}
   }
   if(!cases)return false;if(strong)maybeStrong|=bv;if(weak)maybeWeak|=bv;t.insert(t.end(),u.begin(),u.end());for(int e:t){if(!hits[e]){if(need[e])return false;on[e]=0;changed=1;}if(hits[e]==cases&&!need[e]){need[e]=1;changed=1;}}
  }
  if(pc(maybeStrong)<25||pc(maybeWeak)<5||pc(maybeStrong&sh)<6)return false;
  M ss=strongOnly,ww=weakOnly;if(pc(maybeStrong)==25)strongOnly|=maybeStrong;if(pc(maybeWeak)==5)weakOnly|=maybeWeak;if(pc(maybeStrong&sh)==6)strongOnly|=maybeStrong&sh;
  strongOnly|=X&~maybeWeak;weakOnly|=X&~maybeStrong;if(strongOnly&weakOnly)return false;changed|=ss!=strongOnly||ww!=weakOnly;
  if(!changed)return true;
 }
}
int main(){int n;while(cin>>n){vector<M>S(n);for(M&t:S)cin>>t;M sh;cin>>sh;cout<<ok(S,(1ull<<30)-1,sh)<<endl;}}