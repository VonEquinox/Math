// Read the direct F3 edge-color catalogue, compute exact cost of signed primitive pairs in the star quotient.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <numeric>
using namespace std;
struct rec{array<int,35>w{};int cost=0;}; int coords[777],iT[35][3],ed[7][7],eeends[21][2],leftmap[21][35];
namespace PJoint{struct C3{unsigned x=0,y=0;};C3 starm[7][17];const unsigned FULL=(1u<<21)-1;
inline C3 plus(C3 a,C3 b){unsigned u=FULL^(a.x|a.y),v=FULL^(b.x|b.y);return{(u&b.x)|(a.x&v)|(a.y&b.y),(u&b.y)|(a.x&b.x)|(a.y&v)};}}
#include "pair_gauge.hpp"
int main(int argc,char**argv){if(argc!=2)return 1;int id=0,it=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){eeends[id][0]=i;eeends[id][1]=j;ed[i][j]=ed[j][i]=id++;}int M[35][56]{};for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++){coords[100*i+10*j+k]=it;iT[it][0]=ed[i][j];iT[it][1]=ed[j][k];iT[it][2]=ed[i][k];for(int e:iT[it])M[it][e]=1;M[it][21+it]=1;it++;}
for(int e=1;e<21;e++){int r=e-1,j=r;while(j<35&&!M[j][e])j++;assert(j<35);for(int i=0;i<56;i++)swap(M[r][i],M[j][i]);int z=M[r][e];for(int i=0;i<56;i++)M[r][i]=z*M[r][i]%3;for(int j=0;j<35;j++)if(j!=r&&M[j][e]){int z=M[j][e];for(int i=0;i<56;i++)M[j][i]=(M[j][i]+6-z*M[r][i])%3;}}
for(int e=1;e<21;e++)for(int i=0;i<35;i++)leftmap[e][i]=M[e-1][21+i];for(int e=0;e<21;e++)for(int i:eeends[e]){PJoint::starm[i][1].y|=1u<<e;PJoint::starm[i][2].x|=1u<<e;}PGauge::prep();
ifstream f(argv[1]);string l;vector<rec> roots;int kval=0;while(getline(f,l)){istringstream in(l);string c;in>>c;if(c=="leaf"){rec r;int orb;in>>r.cost>>c>>orb>>c;assert(c=="signal");while(in>>c){int n=c.find(':');r.w[coords[stoi(c.substr(0,n))]]=stoi(c.substr(n+1));}assert(accumulate(r.w.begin(),r.w.end(),0)==r.cost);roots.push_back(r);}else if(l.find("SUMMARY 7 ")==0){int n;in>>n>>c>>kval;assert(n==7&&kval==1);}}assert(kval);
int ii=0;for(auto&r:roots){PJoint::C3 u;int a[21]={};for(int e=1;e<21;e++){for(int i=0;i<35;i++)a[e]+=leftmap[e][i]*((r.w[i]+kval)%3);a[e]%=3;if(a[e]==1)u.x|=1u<<e;if(a[e]==2)u.y|=1u<<e;}for(int t=0;t<35;t++)assert((a[iT[t][0]]+a[iT[t][1]]+a[iT[t][2]])%3==(r.w[t]+kval)%3);cout<<ii++<<' '<<r.cost;for(int c=0;c<=3;c++)cout<<' '<<PGauge::minimal(u,c);cout<<'\n';}cout<<"COMPLETE genuine price quotient classes "<<ii<<endl;}
