#include <iostream>
#include <cassert>
#include <algorithm>
#include <vector>
using namespace std;int P=9,Q=9;vector<int> R,C,d,e;int bc(int x){return __builtin_popcount(x);}
#include "marked_sources43.hpp"
int main(){marked43::setup();int nt=0,assigns=0;for(int D=2;D<=7;D++)for(int g=0;g<D;g++)for(int zero=0;zero<2;zero++){int k=1;for(int j=0;j<D;j++)k*=3;int vals[64];fill(vals,vals+64,-1000);int mn=100,mx=-1;
 for(int i=0;i<k;i++){int code=i,state[8],uv[3]={};for(int j=0;j<D;j++){state[j]=code%3;uv[state[j]]++;code/=3;}bool ok=true;for(int j=1;j<=g;j++)if(!((state[0]==0&&state[j]==2)||(state[0]==2&&state[j]==0)))ok=false;if(!ok||uv[0]<zero||uv[1]+uv[2]==0)continue;
 int m=uv[2],t=uv[2]+uv[1],T[5]={};for(int j=0;j<D;j++)for(int l=0;l<j;l++){int a=min(state[j],state[l]),b=max(state[j],state[l]);if(a==0&&b==1)T[0]++;if(a==0&&b==2)T[1]++;if(a==1&&b==1)T[2]++;if(a==1&&b==2)T[3]++;if(a==2&&b==2)T[4]++;}
 int f1=T[0]+2*T[1]+T[3]+2*T[4],f2=T[0]+2*T[1]+2*T[2]+T[3];mn=min(mn,m);mx=max(mx,m);for(int z=0;z<marked43::nW;z++){auto w=marked43::w[z];vals[z]=max(vals[z],w.a*f1+(4-w.a)*f2+w.m*m-w.n*t);}assigns++;}
 auto t=marked43::T[D][g][zero];for(int y=0;y<marked43::nW;y++)assert(t.v[y]==vals[y]);assert(t.amin==mn&&t.amax==mx);nt++;}
 cout<<"PASS all "<<nt<<" full marked star-profile states, direct exhaustive ternary assignments "<<assigns<<", all "<<marked43::nW<<" aggregated dual checks exactly agree\n";}
