// Disjoint exact branching: for a deficient point choose its first allowable hit in the multiset, and forbid all earlier hitters for remaining sheets. Distinct orderings are never counted twice. No solver.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;using A=array<int,10>;using Q=array<int,15>;int cuts[10],len=0;vector<int>H,on[15];int nn,aa,bb;set<vector<int>>R;
int pop(int a){return __builtin_popcount((unsigned)a);}
void count0(Q req,int n,vector<unsigned char>&avail,vector<int>&picked){
 int maxr=*max_element(req.begin(),req.end()),sum=accumulate(req.begin(),req.end(),0);if(maxr>n||sum>6*n)return;
 if(!n){if(!maxr){auto cp=picked;sort(cp.begin(),cp.end());assert(R.insert(cp).second);}return;}assert(maxr>0);int p=-1,sz=100000;int must=0,need=0;for(int i=0;i<15;i++){if(req[i]==n)must|=1<<i;if(req[i])need|=1<<i;}
 auto good=[&](int id){return avail[id]&&(H[id]&must)==must&&sum-pop(H[id]&need)<=6*(n-1);};
 for(int i=0;i<15;i++)if(req[i]==maxr){int r=0;for(int id:on[i])r+=good(id);if(r<sz)sz=r,p=i;}if(!sz)return;vector<int>ban;
 for(int id:on[p])if(good(id)){picked.push_back(id);Q r=req;for(int i=0;i<15;i++)if(r[i]&&((H[id]>>i)&1))r[i]--;count0(r,n-1,avail,picked);picked.pop_back();avail[id]=0;ban.push_back(id);}for(int id:ban)avail[id]=1;
}
int main(int ac,char**av){ifstream f(av[1]);int h;while(f>>h){assert(h>0&&!((1<<15)&h));if(pop(h)<8){int i=H.size();H.push_back(h);for(int s=0;s<15;s++)if((h>>s)&1)on[s].push_back(i);}}assert(H.size()==410);array<int,2>E[10];int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){E[k]={i,j};for(int s=1;s<16;s++)if((s>>i^s>>j)&1)cuts[k]|=1<<(s-1);k++;}vector<A>p;array<int,5>q{0,1,2,3,4};do{A z{};for(int j=0;j<10;j++){array<int,2>t{q[E[j][0]],q[E[j][1]]};sort(t.begin(),t.end());z[j]=find(E,E+10,t)-E;}p.push_back(z);}while(next_permutation(q.begin(),q.end()));vector<char>seen(59049);int totals[2]{},nG[2]{},nlabel[2]{};vector<unsigned char>avail(H.size(),1);vector<int>picked;
 for(int g=0;g<59049;g++){if(seen[g])continue;A a{};int v=g,c=0;for(auto&j:a){c+=j=v%3;v/=3;}if(c!=10&&c!=11)continue;set<int>orb;for(auto&z:p){int h=0;for(int i=9;i>=0;i--)h=3*h+a[z[i]];orb.insert(h);seen[h]=1;}assert(*orb.begin()==g);Q r{};for(int s=0;s<15;s++){int cnt=0;for(int j=0;j<10;j++)if(cuts[j]>>s&1)cnt+=a[j];r[s]=max(0,7-cnt);}R.clear();count0(r,15-c,avail,picked);if(!R.empty()){nG[c-10]++;nlabel[c-10]+=orb.size();totals[c-10]+=R.size()*orb.size();}}
 cerr<<"independent native 4D enumeration: "<<nG[0]<<'/'<<nlabel[0]<<'/'<<totals[0]<<", "<<nG[1]<<'/'<<nlabel[1]<<'/'<<totals[1]<<endl;assert(totals[0]==824&&totals[1]==180&&nG[0]==7&&nlabel[0]==321&&nG[1]==1&&nlabel[1]==10);}
