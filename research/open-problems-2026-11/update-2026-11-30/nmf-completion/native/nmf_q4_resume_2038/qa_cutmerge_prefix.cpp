#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;using B=__uint128_t;int P,Q,dummy;vector<int> d,e,R,C;vector<B>cover;B pairIncident[16],need;int bc(int x){return __builtin_popcount(x);}
#include "cut_merge43.hpp"
const int KK[]={0,2,5,9,14,20,27,35};
bool direct(const vector<int>&X,int mask,int j,int k,const vector<int>&deg,const vector<int>&other){int s=bc(mask);if(!s||s>=8)return false;int led=0;for(int z=mask;z;z&=z-1)led+=other[__builtin_ctz(z)];
 if(s>1)return led+deg[j]+deg[k]-2*s>=43-KK[7-s];
 vector<int> u;for(int v=0;v<(int)X.size();v++)if(v!=j&&v!=k)u.push_back(deg[v]-bc(mask&X[v]));u.push_back(deg[j]+deg[k]-2);sort(u.rbegin(),u.rend());for(int n=0,sum=0;n<7;n++){sum+=u[n];if(43-led-sum<=KK[6-n])return true;}return false;}
int main(){mt19937 g(1843);int pn=0,posit=0,rc=0;while(pn<220){P=9+g()%2;Q=9+g()%2;R.assign(P,0);d.assign(P,0);e.assign(Q,0);vector<int>rf(Q);for(int E=0;E<43;){int i=g()%P,j=g()%Q;if((R[i]>>j&1)||d[i]>=7||e[j]>=7)continue;R[i]|=1<<j;rf[j]|=1<<i;d[i]++;e[j]++;E++;}
 if(*min_element(d.begin(),d.end())<2||*min_element(e.begin(),e.end())<2)continue;pn++;int F=(1<<Q)-1;cover.assign(F+1,0);for(int x=0;x<=F;x++){int t=0;for(int j=0;j<Q;j++)for(int k=0;k<j;k++,t++)if((x>>j&1)&&(x>>k&1))cover[x]|=B(1)<<t;}need=cover[F];for(int j=0;j<Q;j++)pairIncident[j]=need^cover[F^(1<<j)];
 cut43::setup();C.assign(Q,0);B seen=0;for(int h=0;h<P;h++){int x=R[h];B nxt=cut43::next(h,x,seen);for(int j=0;j<Q;j++)if(x>>j&1)C[j]|=1<<h;seen|=cover[x];cut43::extra[h+1]=nxt;
  B ex=0;for(int j=0;j<Q;j++)for(int k=0;k<j;k++)if(direct(C,C[j]&C[k],j,k,e,d))ex|=cover[(1<<j)|(1<<k)];assert(nxt==ex);posit+=__builtin_popcountll((uint64_t)nxt);
  for(int i=0;i<h;i++)if(cut43::bad(h,i,R[h]&R[i])){assert(direct(R,R[h]&R[i],i,h,d,e));rc++;}
 }}
 assert(posit&&rc);cout<<"PASS 220 actual incidence graphs with 43 observations: all prefix stored repeat sets equal full independent recomputation; repeated obligations "<<posit<<"; every "<<rc<<" claimed row reductions survived full row checking.\n";}
