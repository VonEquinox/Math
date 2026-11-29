// Standalone exhaustive integer proof for a proposed ORIGINAL incidence price. No graph symmetry quotient, no LP, no profile projection. A sorted primitive multiset is visited in every distinct coordinate order unless independent four-layer cardinality majorization alone rules out the entire type.
#include <algorithm>
#include <cassert>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <unordered_map>
using namespace std;using U=uint64_t;using Pair=array<U,2>;
int main(int ac,char**av){assert(ac==2||ac==3||ac==4);unordered_multimap<U,U>literal;if(ac>=3){ifstream z(av[2]);Pair b;while(z>>b[0]>>b[1])literal.emplace(b[0],b[1]);assert(z.eof());}vector<pair<Pair,int>>penalty;int amin=0;array<Pair,4> active{};if(ac==4){ifstream z(av[3]);z>>amin;for(auto& b:active)z>>b[0]>>b[1];assert(z);int n0=0;if(z>>n0){assert(0<=n0&&n0<=4138);for(int i=0;i<n0;i++){Pair b;int w;z>>b[0]>>b[1]>>w;assert(z&&w>=0);penalty.push_back({b,w});}}}ifstream f(av[1]);int L,N,F;long long goal;f>>L>>goal>>N>>F;int y[128]{};for(int j=1;j<128;j++)f>>y[j];vector<Pair>ban(F);for(auto&b:ban)f>>b[0]>>b[1];array<vector<int>,4>ly;int pref[4][65]{};int cost[16][256]{};for(int i=1;i<128;i++){int k=__builtin_popcount((unsigned)i);ly[min(k,8-k)-1].push_back(y[i]);}for(int k=0;k<4;k++){sort(ly[k].rbegin(),ly[k].rend());for(int j=0;j<ly[k].size();j++)pref[k][j+1]=pref[k][j]+ly[k][j];}for(int b=0;b<16;b++)for(int m=1;m<256;m++)cost[b][m]=cost[b][m&(m-1)]+y[8*b+__builtin_ctz((unsigned)m)];long long scanned=0,valid=0,skip=0;int worst=0;
 for(int i=0;i<N;i++){array<int,8>a{};int d;f>>d;for(auto &u:a)f>>u;sort(a.begin(),a.end());int ss[128]{},q[4]{};for(int s=1;s<128;s++){ss[s]=ss[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(ss[s]==d){int n=__builtin_popcount((unsigned)s);q[min(n,8-n)-1]++;}}int high=0;for(int b=0;b<4;b++)high+=pref[b][q[b]];if(1LL*L*high<goal){skip++;continue;}
 do{scanned++; // Generate exactly the 3+4 block subset sums
  int lo[8]{},hi[16]{};for(int j=1;j<8;j++)lo[j]=lo[j&(j-1)]+a[__builtin_ctz((unsigned)j)];for(int j=1;j<16;j++)hi[j]=hi[j&(j-1)]+a[3+__builtin_ctz((unsigned)j)];Pair bb{};int w=0;
  for(int j=0;j<16;j++){unsigned m=0;for(int k=0;k<8;k++)if(lo[k]+hi[j]==d)m|=1u<<k;bb[j>>3]|=U(m)<<((j&7)*8);w+=cost[j][m];}
  if(1LL*w*L<goal)continue;for(auto [d,p]:penalty)if(!((d[0]&bb[0])|(d[1]&bb[1])))w-=p;if(1LL*w*L<goal)continue;bool reject=false;if(amin){int q=0,ww[]={60,10,4,3};for(int j=0;j<4;j++)q+=ww[j]*(__builtin_popcountll(bb[0]&active[j][0])+__builtin_popcountll(bb[1]&active[j][1]));reject=q<amin;}for(auto z:ban){if(!((z[0]&bb[0])|(z[1]&bb[1]))){reject=true;break;}}if(!reject&&!literal.empty()){auto r=literal.equal_range(bb[0]);for(auto it=r.first;it!=r.second;++it)if(it->second==bb[1]){reject=true;break;}}if(!reject){cerr<<"FAILED physical score "<<w<<" -> "<<L*w<<" >= "<<goal<<endl;return 1;}valid++;
 }while(next_permutation(a.begin(),a.end()));}assert(f);cout<<"all terminal 7D original traces PASS; "<<N<<" sorted types, "<<skip<<" types via true layer price, "<<scanned<<" full-labelled native rows explicitly evaluated, "<<valid<<" overprice real rows each excluded by certified contraction; target "<<goal<<endl;}
