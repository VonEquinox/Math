#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <numeric>
#include <cassert>
int P=9,Q=9;std::vector<int>R,C,e;
#include "verified_prefix_atlas43_v2.hpp"
#undef V43_LEN
#undef V43_FNV
#include "verified_prefix_ordered43_ext5.hpp"
int main(int argc,char**argv){using namespace prefixatlas43;init();prefixnew43::init();std::mt19937 rng(174327);long long n0=0,matched=0,a[10]{},concrete=0;
for(int tx=0;tx<1800;tx++){
 int X[12]{},Y[12]{},u[9],v[9];std::iota(u,u+9,0);std::iota(v,v+9,0);std::shuffle(u,u+9,rng);std::shuffle(v,v+9,rng);
 for(int i=0;i<9;i++)for(int j=0;j<=i;j++){int x=i,y=j;if(i!=j&&rng()%2)std::swap(x,y);X[u[x]]|=1<<v[y];Y[v[y]]|=1<<u[x];}
 for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(rng()%9==0){X[i]|=1<<j;Y[j]|=1<<i;}
 int xs=(1<<(4+rng()%6))-1;
 for(int mask=xs;mask;mask=(mask-1)&xs){int n=__builtin_popcount((unsigned)mask);if(n<4||n>7||K[n].empty())continue;assert(!matches(X,9,mask,n)&&!matches(Y,9,mask,n)&&!prefixnew43::matches(X,9,mask,n)&&!prefixnew43::matches(Y,9,mask,n));concrete+=2;}
}
std::cout<<"PASS actual rank-nine fooling examples: "<<concrete<<" explicit source subpatterns both orientations cannot match a low-rank proof\n";
long long before=0,delta=0,both=0;std::string line;while(getline(std::cin,line)){std::istringstream ss(line);int X[12]{},Y[12]{};for(int i=0;i<9;i++){ss>>X[i];for(int j=0;j<9;j++)if((X[i]>>j)&1)Y[j]|=1<<i;}n0++;bool ok=false;
 for(int t=4;t<=7&&!ok;t++)for(int m=1;m<512;m++)if(__builtin_popcount((unsigned)m)==t&&!K[t].empty()){
  if(matches(X,9,m,t)||matches(Y,9,m,t)){a[t]++;ok=true;break;}}
 bool s=false;for(int m=1;m<512&&!s;m++)if(int h=__builtin_popcount((unsigned)m);h>=4&&h<=7&&!prefixnew43::K[h].empty()&&(prefixnew43::matches(X,9,m,h)||prefixnew43::matches(Y,9,m,h)))s=true;if(ok)before++;if(s&&ok)both++;if(s&&!ok&&delta++<5)std::cout<<"physical new cylinder "<<line<<"\n";if(ok||s)matched++;
}
std::cout<<"PASS actual old "<<before<<" additional "<<delta<<" intersection "<<both<<" checked union "<<matched<<" CALIBRATION original unsigned masks "<<n0<<" proven by current early entire cylinders up to transpose and one-cell subshadows "<<matched<<" first h4/h5/h6/h7 "<<a[4]<<"/"<<a[5]<<"/"<<a[6]<<"/"<<a[7]<<"\n";
}
