#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
#include <iostream>
#include <random>
#include "joint_minor_order43.hpp"
int main(){using namespace jointorder43;init(3,3);assert(accept(0,1,0,1));assert(accept(0,1,2,0));assert(accept(0,2,1,2));assert(!accept(1,2,2,1));
 long long n=0;std::mt19937 z(717031);for(int q=0;q<3000;q++){int M[7][7],h=3+z()%5,w=3+z()%5;for(int i=0;i<h;i++)for(int j=0;j<w;j++)M[i][j]=z()%9;init(h,w);
  for(int c=0;c<150;c++){int i=z()%h,k=z()%h,a=z()%w,b=z()%w;if(M[i][a]*M[k][b]>M[i][b]*M[k][a]){assert(accept(i,k,a,b));n++;}}
  for(int i=0;i<h;i++)for(int k=i+1;k<h;k++){auto &r=grp(0,i,k);for(int a=0;a<w;a++)for(int b=0;b<w;b++)if(r.v[a]>>b&1)assert(M[i][a]*M[k][b]>M[i][b]*M[k][a]);}}
 std::cout<<"PASS joint row-column minor order: four-factor circuit found and 3000 random integer matrices, "<<n<<" supplied strict minors; all closure-derived cross products exact.\n";}
