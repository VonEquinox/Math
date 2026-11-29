// Exact labelled six-frequency necessary exhaustion for a fixed low-exception 7-cover spectral profile.
// One exceptional orientation may be fixed by common S8 relabelling because the special raw trace is sixth-order silent.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using namespace std;using Z=array<int,28>;using P=array<int,4>;using A=array<int,8>;
vector<array<int,2>>E;vector<vector<Z>>type;vector<int>ord;vector<vector<int>>cliques;
vector<int>cat,mn,mx;vector<Z>suflo,sufhi;Z V{},D{},disp[4];P K;
int pos,neg,clow,chigh;long long nodes,good;ofstream out;
int pc(unsigned v){return __builtin_popcount(v);}
int step(char s){return int(s)-'0';}
bool final(Z const&Y){
 Z R{};array<int,8>dv{};
 for(int i=0;i<28;i++){
  int a=Y[i]+7;if(a<-(pos+neg)||a>pos+neg||(pos-neg-a)%2)return false;R[i]=(pos-neg-a)/2;dv[E[i][0]]+=R[i];dv[E[i][1]]+=R[i];
 }
 for(int i:dv)if(i<clow||i>chigh||(i-clow)%2)return false;
 for(int sub=0;sub<(int)cliques.size();sub++){
  auto&v=cliques[sub];int s=0;for(int t:v)s+=R[t];if(s<mn[sub]||s>mx[sub])return false;
  if(v.size()==3&&s%2)return false;
 }
 return true;
}
void walk(int k,Z S,int prev=-1){
 if(k==(int)cat.size()){
  if(final(S)){good++;for(int v:S)out<<v<<' ';out<<'\n';}
  return;
 }
 nodes++;int id=cat[k],a=(k&&id==cat[k-1])?prev:0;if(a<0)a=0;int b=k?type[id].size():1;
 for(int j=a;j<b;j++){
  auto &t=type[id][j];Z R;bool ok=true;
  for(int i=0;i<28;i++){R[i]=S[i]+t[i];if(R[i]+suflo[k+1][i]+7>pos+neg||R[i]+sufhi[k+1][i]+7<-(pos+neg)){ok=false;break;}}
  if(ok)walk(k+1,R,j);
 }
}
int main(int n,char**v){assert(n==4);ifstream f(v[1]),g(v[2]);out.open(v[3]);for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)E.push_back({i,j});
 int ntype;f>>ntype;
 for(int i=0;i<ntype;i++){int ns;f>>ns;type.emplace_back(ns);for(auto &a:type.back())for(int &j:a)f>>j;assert(f);}
 vector<int>list;for(int q=1;q<255;q++){
  int d=pc(q);if(d<3||d>7)continue;vector<int>l;for(int i=0;i<28;i++)if((q>>E[i][0]&1)&&(q>>E[i][1]&1))l.push_back(i);
  cliques.push_back(l);list.push_back(d);
 }
 int id,L;
 while(g>>id>>K[0]>>K[1]>>K[2]>>K[3]>>L){
  assert(g);cat.resize(L);for(auto &x:cat)g>>x;
  pos=K[1]+K[3];neg=K[0]+K[2];
  int sta=2*K[1]+4*K[3]-K[0]-3*K[2];clow=sta-6*K[0]-2*K[2];chigh=sta+4*K[1];
  mn.clear();mx.clear();for(int d:list){int a=0,b=0;for(int s=1;s<=4;s++){int low=100,high=-1;for(int j=max(0,s+d-8);j<=min(s,d);j++)low=min(low,j*(d-j)),high=max(high,j*(d-j));if(s&1)a-=K[s-1]*high,b-=K[s-1]*low;else a+=K[s-1]*low,b+=K[s-1]*high;}mn.push_back(a);mx.push_back(b);}
  sort(cat.begin(),cat.end(),[&](int a,int b){if(type[a].size()!=type[b].size())return type[a].size()>type[b].size();return a<b;});
  suflo.clear();sufhi.clear();suflo.resize(L+1);sufhi.resize(L+1);
  for(int j=L-1;j>=0;j--)for(int i=0;i<28;i++){int a=10000,b=-10000;for(auto&t:type[cat[j]])a=min(a,t[i]),b=max(b,t[i]);suflo[j][i]=suflo[j+1][i]+a;sufhi[j][i]=sufhi[j+1][i]+b;}
  nodes=good=0;out<<"case "<<id<<"\n";walk(0,{});cout<<"CASE "<<id<<" size "<<L<<" noded "<<nodes<<" signed spectra "<<good<<endl;
 }
}
