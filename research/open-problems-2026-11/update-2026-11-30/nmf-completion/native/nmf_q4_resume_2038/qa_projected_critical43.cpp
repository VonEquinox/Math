#include "projected_critical43.hpp"
#include <iostream>
#include <numeric>
#include <random>
int main(){using namespace projectedcrit43;std::mt19937 rng(771739);long long stages0=0,nsat=0,n=0,xors=0,clauses=0;
for(int r=1;r<=7;r++)for(int t=0;t<1100;t++){
 int p=r+1,M=(p*(p+1))/2;std::vector<int> perm(p),pp(p),dc(p),dr(p);std::iota(perm.begin(),perm.end(),0);pp=perm;std::shuffle(pp.begin(),pp.end(),rng);std::shuffle(perm.begin(),perm.end(),rng);
 int g[12][12]{};for(int i=0;i<p;i++)g[i][i]=2;for(int i=0;i<p;i++)for(int j=0;j<i;j++)if(t%3?bool(rng()&1):bool(t&1))g[i][j]=1;else g[j][i]=1;
 int ix=0;std::vector<Gr> R(p),C(p);Mask truth=0;
 for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(g[pp[x]][perm[y]]){R[x].sup|=1<<y;C[y].sup|=1<<x;R[x].id[y]=C[y].id[x]=ix;if(g[pp[x]][perm[y]]==2)truth|=1ULL<<ix;ix++;dc[y]++;dr[x]++;}
 assert(ix==M);int h=t%3?std::max(1,p-(int)(rng()%4)):p;R.resize(h);std::vector<Gr>sat;for(int j=0;j<p;j++)if(!(C[j].sup>>h))sat.push_back(C[j]);
 S sys(M,r,42,110);sys.truth=truth;sys.audit=true;int f=42;plane(sys,R,p,dc,r,M,3,f);if(!sat.empty()){f=42;plane(sys,sat,p,dr,r,M,3,f);}assert(!sys.rejects());clauses+=sys.C.size();xors+=sys.xn;nsat+=sat.size();n++;
}std::cout<<"PASS true concrete obstruction data all prefixes both orientations "<<n<<" known saturated cols "<<nsat<<" real partial or child stages "<<states<<" actual clauses "<<clauses<<" transported singleton opposite signs "<<xors<<"\n";}

