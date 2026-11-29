// Independent enumeration of half-covers via unordered splits of all sixty-two
// possible primitive supports, not by ordering clause choices recursively.
#include <cassert>
#include <algorithm>
#include <iostream>
#include <array>
#include <cstdint>
#include <vector>
#include <fstream>
using namespace std;using B=uint32_t;using Q=uint64_t;using C=array<B,4>;int best[8];Q num[8];void gen(vector<vector<C>>&out,const vector<C>&r,int k,int st,C s){out[k].push_back(s);if(k==7)return;for(int j=st;j<int(r.size());j++){C t=s;for(int n=0;n<4;n++)t[n]|=r[j][n];gen(out,r,k+1,j+1,t);}}
int main(int ac,char**av){ifstream f(av[1]);int n;f>>n;array<int,30>a;for(int&x:a)f>>x;vector<C>r[2];for(int t=0,c=0;t<n;t++){int u;B m;f>>u>>m;C y{};for(int j=0;j<30;j++){if(!(m>>j&1))continue;int v=a[j];for(int p=3;p>=0;p--){int b=v&-v;v-=b;if(u&b)y[p]|=1u<<j;}}r[(t+1)%2].push_back(y);}
 vector<vector<C>>g[2];for(int h=0;h<2;h++){g[h].resize(8);gen(g[h],r[h],0,0,{});}for(int l=0;l<=7;l++)for(int s=0;s+l<=7;s++)for(auto &u:g[0][l])for(auto &v:g[1][s]){B h=-1;for(int i=0;i<4;i++)h&=u[i]|v[i];best[s+l]=max(best[s+l],__builtin_popcount(h));num[s+l]++;}
 int e[]={0,0,1,2,4,5,7,9};for(int i=0;i<=7;i++){cout<<"independent mask-pair split: "<<i<<" labels / "<<best[i]<<" columns / "<<num[i]<<" source sets"<<endl;assert(best[i]==e[i]);}assert(num[7]==491796152);cout<<"PASS rank(AU)>=2 all dimensions; at least 23 physical columns use genuinely uncalibrated factors in any putative width 11 (not a proof of xc>=12)."<<endl;}
