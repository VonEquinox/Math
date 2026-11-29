// Disjoint exact branching: for a deficient point choose its first allowable hit in the multiset, and forbid all earlier hitters for remaining sheets. Distinct orderings are never counted twice. No solver.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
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
int main(int ac,char**av){assert(ac==5);int wanted=atoi(av[4]);assert(wanted>=12&&wanted<=14);ifstream f(av[1]),gc(av[2]);ofstream out(av[3]);int h;while(f>>h){assert(h>0&&!((1<<15)&h));if(pop(h)<8){int i=H.size();H.push_back(h);for(int s=0;s<15;s++)if((h>>s)&1)on[s].push_back(i);}}assert(H.size()==410);int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){for(int s=1;s<16;s++)if((s>>i^s>>j)&1)cuts[k]|=1<<(s-1);k++;}vector<unsigned char>avail(H.size(),1);vector<int>picked;long long total=0,classified=0;string ln;while(getline(gc,ln)){istringstream q(ln);int c,g,orb,ok;q>>c>>g>>orb>>ok;if(c!=wanted||!ok)continue;Q r{};for(int s=0;s<15;s++){int cnt=0;for(int j=0;j<10;j++)if(cuts[j]>>s&1)cnt+=(g>>(2*j))&3;r[s]=max(0,7-cnt);}R.clear();count0(r,16-c,avail,picked);assert(!R.empty());out<<g<<' '<<orb<<' '<<R.size()<<endl;for(auto&row:R){for(auto id:row)out<<(H[id]<<1)<<' ';out<<'\n';}total+=orb*R.size();classified++;}cerr<<"16/7 full raw projected templates c="<<wanted<<" graph orbits "<<classified<<" labelled systems "<<total<<endl;}