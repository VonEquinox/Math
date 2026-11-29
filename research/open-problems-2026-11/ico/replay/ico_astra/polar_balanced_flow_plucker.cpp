// Independent selected-face Hall bound. For a chosen set T, every j is a capacitated bipartite-flow instance:
// each F supplies <=cap_Fj, only original cells incident to F may receive this flow, and each cell receives <=w_ij.
// Any interval of selected faces I therefore contributes <=min(sum_I cap, w(union of their incident cells)).
// Sum over a partition of the ordered chosen faces, minimize over cuts into PREFIX + last singleton at each recursion.
// This is an UPPER bound on the actual total of the selected factors. Also precompute every two-face Hall cut.
#include <algorithm>
#include <bits/stdc++.h>
#include <array>
#include <bitset>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;using I=int64_t;using Mask=uint32_t;using Cells=bitset<1000>;using Q=array<I,32>;using J=array<Mask,32>;
struct F0{Cells cells;Q c;J m;};int n,R;I M,sy;Q d;vector<F0>F;I sw[32][4][256];I weight(int j,Mask m){return sw[j][0][m&255]+sw[j][1][(m>>8)&255]+sw[j][2][(m>>16)&255]+sw[j][3][(m>>24)&255];}
vector<bitset<6500>> adj;Cells all;long long nodes,leaves,edges;bool timeout0;double tim;chrono::steady_clock::time_point start0;
#include "polar_plucker_rank.hpp"
set<vector<int>>plTemplates;vector<int>selPf;long long cutTemplate=0;
bool rec(vector<int> const& pool,Cells const& covered,J const&m,Q const& ub,int L,const Mat&mr){
 ++nodes;if(tim>0&&(nodes&2047)==0&&chrono::duration<double>(chrono::steady_clock::now()-start0).count()>tim){timeout0=true;return false;}
 if(!L){if(covered!=all||ub!=d)return false;leaves++;auto v=selPf;sort(v.begin(),v.end());if(plTemplates.count(v)){cutTemplate++;return false;}cout<<"NONSTANDARD";for(int i:v)cout<<" "<<i;cout<<endl;return true;}
 vector<int> good;array<int,1000> available{};Q avcap{};Cells cover=covered;
 for(int f:pool){Mat z=mr;if(!tryFace(z,f))continue;
  I maxgain=I(L-1)*M;
  for(int j=0;j<32;j++)maxgain+=min({d[j],ub[j]+F[f].c[j],weight(j,m[j]|F[f].m[j])});
  if(maxgain<sy)continue;
  good.push_back(f);cover|=F[f].cells;
  for(int j=0;j<32;j++)avcap[j]+=F[f].c[j];
  for(int e=0;e<n;e++)if(F[f].cells[e])available[e]++;
 }
 if(cover!=all||(int)good.size()<L)return false;for(int j=0;j<32;j++)if(ub[j]+avcap[j]<d[j])return false;
 int pivot=-1,opt=R+1,cj=-1;for(int e=n-1;e>=0;e--)if(!covered[e]&&available[e]<opt){pivot=e;opt=available[e];}
 for(int j=31;j>=0;j--)if(ub[j]<d[j]){int h=0;for(int f:good)if(F[f].c[j])h++;if(h<opt){opt=h;cj=j;pivot=-1;}}
 assert(opt>0&&opt<=R);vector<int>opts;for(int f:good)if(pivot>=0?F[f].cells[pivot]:F[f].c[cj]>0)opts.push_back(f);assert((int)opts.size()==opt);bitset<6500>used;
 for(auto p=opts.rbegin();p!=opts.rend();++p){int f=*p;used.set(f);vector<int>next;for(int h:good)if(!used[h]&&adj[f][h])next.push_back(h);if((int)next.size()<L-1)continue;
  Q z;J y;for(int j=0;j<32;j++){y[j]=m[j]|F[f].m[j];z[j]=min({d[j],ub[j]+F[f].c[j],weight(j,y[j])});}
  Mat mm=mr;assert(tryFace(mm,f));selPf.push_back(f);if(rec(next,covered|F[f].cells,y,z,L-1,mm))return true;selPf.pop_back();if(timeout0)return false;
 }return false;}
int main(int a,char**v){tim=a>1?stod(v[1]):0;cin>>n>>R;assert(n<=1000&&R<=6500);for(auto&t:d)cin>>t;sy=accumulate(d.begin(),d.end(),I(0));
 for(int e=0;e<n;e++){int h,x;cin>>h;while(h--)cin>>x;all.set(e);}
 F.resize(R);for(auto&f:F){int h,x;cin>>h;while(h--){cin>>x;f.cells.set(x);}for(auto&t:f.c)cin>>t;M=max(M,accumulate(f.c.begin(),f.c.end(),I(0)));}
 vector<I>w(n);for(I&t:w)cin>>t;array<int,32>off{};for(int e=0;e<n;e++){int j;cin>>j;int k=off[j]++;assert(k<32);for(int f=0;f<R;f++)if(F[f].cells[e])F[f].m[j]|=1u<<k;for(int t=0;t<256;t++)if(t>>(k%8)&1)sw[j][k/8][t]+=w[e];}assert(cin&&sy>11*M);
 for(int j=0;j<32;j++)assert(weight(j,~0u)==d[j]);for(auto &f:F)for(int j=0;j<32;j++)f.c[j]=min(f.c[j],weight(j,f.m[j]));
 adj.resize(R);I th=sy-10*M;
 for(int f=0;f<R;f++)for(int g=0;g<f;g++){I h=0;for(int j=0;j<32;j++)h+=min(F[f].c[j]+F[g].c[j],weight(j,F[f].m[j]|F[g].m[j]));if(h>=th){adj[f].set(g);adj[g].set(f);edges++;}}
 cout<<"pair Hall compatibility "<<edges<<" of "<<I(R)*(R-1)/2<<", threshold "<<th<<", M "<<M<<endl;
 vector<int>p(R);iota(p.begin(),p.end(),0);start0=chrono::steady_clock::now();assert(a>=4);pRead(v[2],R);{ifstream inp(v[3]);int m;inp>>m;for(int i=0;i<m;i++){vector<int>vv(12);for(int&k:vv)inp>>k;plTemplates.insert(vv);}assert(inp);}bool found=rec(p,{},{},{},12,Mat{});
 cout<<(found?"RELAXED COVER":timeout0?"OPEN/TIMEOUT":"NONE")<<" exact paired templates "<<cutTemplate<<" Pluecker-rejections "<<cutP<<" independent Hall-union integer branches "<<nodes<<" terminal families "<<leaves<<endl;}
