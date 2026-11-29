#define main previous_generic_demo
#include "generic_second_low.cpp"
#undef main
#include <random>
#include <numeric>
int main(){init();std::mt19937 rng(73);std::vector<int> v(105);std::iota(v.begin(),v.end(),0);for(int r=0;r<48;r++){V d{};P h{};for(int i=0;i<r%7;i++){auto &c=Y[rng()%105];for(int j=0;j<35;j++)d[j]+=c.q[j];for(int j=0;j<21;j++)h[j]+=c.h[j];}for(int i=0;i<r%9;i++){int t=rng()%35;d[t]+=3;auto z=Z[t][rng()%4];for(int j=0;j<21;j++)h[j]+=z[j];}for(int j=0;j<r%13;j++)h[rng()%21]+=4;Branch b;b.goal=h;b.search(v,d);assert(b.could);}cout<<"PASS independent native low recovered all 48 known feasible 35/21 spectra; repeated Y,Z and edge columns allowed."<<endl;}
