// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 31-cover in dimension six. Unlike switch.py it
// reconstructs the switching class from degree TWO, not degree four. No solver,
// external data files or precomputed hypergraphs. C++17 standard library only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=31;
void comp(int left,int i,Bv& b){
 if(i==6){b[i]=left;cols.push_back(b);return;}
 for(int a=0;a<=left;a++){b[i]=a;comp(left-a,i+1,b);}
}
void makemasks(int start,int n,int m,vector<int>& out){
 if(!n){out.push_back(m);return;}for(int j=start;j<7;j++)makemasks(j+1,n-1,m|(1<<j),out);
}
int mk(Bv b){return colid.at(b);}
void init(){
 Bv b{};comp(5,0,b);assert(cols.size()==462);
 for(int j=0;j<462;j++)colid[cols[j]]=j;
 for(int s:{1,2,3})makemasks(0,s,0,split);
 for(int s:{0,2,4,6})makemasks(0,s,0,walsh);
 makemasks(0,2,0,edge);makemasks(0,3,0,tr);
 for(int i=0;i<63;i++)sr[split[i]]=i;
 for(int i=0;i<64;i++)wid[walsh[i]]=i;
 for(int i=0;i<21;i++)er[edge[i]]=i;
 // Direct incidence sum in 64 unordered bipartitions (the empty split is never hit).
 for(auto b:cols){W w{};int wt=0;for(int s:split){
  int tot=0;for(int i=0;i<7;i++)if(s>>i&1)tot+=b[i];
  if(tot!=pop(s)-1)continue;wt+=pop(s)==1?10:pop(s)==2?2:1;
  for(int h=0;h<64;h++)w[h]+=(pop(s&walsh[h])%2?-1:1);
 }assert(wt==60);fw.push_back(w);}
 for(int i=0;i<7;i++){
  Bv x{};x[i]=5;c5[i]=mk(x);
  for(int j=0;j<7;j++)if(i!=j){
   x={};x[i]=3;x[j]=2;c32[i][j]=mk(x);sorted32.push_back(mk(x));
   x={};x[i]=1;x[j]=4;c41[i][j]=mk(x);
  }
  for(int h:edge)if(!(h>>i&1)){
   x={};x[i]=1;for(int j=0;j<7;j++)if(h>>j&1)x[j]=2;c221[i].push_back(mk(x));
  }
 }
 G g={0,1,2,3,4,5,6};
 do{permutations7.push_back(g);array<int,128> m{};vector<int> cm;
 for(int a=0;a<128;a++)for(int i=0;i<7;i++)if(a>>i&1)m[a]|=1<<g[i];
 for(auto c:cols){Bv nc{};for(int i=0;i<7;i++)nc[g[i]]=c[i];cm.push_back(mk(nc));}
 pm.push_back(m);pc.push_back(cm);
 }while(next_permutation(g.begin(),g.end()));
}
