#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(int N:{2,3}){I t=N==2?I{0,1,3}:I{0,1,2,4};I s=t;for(auto &v:s)v*=2;for(auto [k,l]:vector<pair<int,int>>{{6,0},{7,1}}){int D=2*N+(N+1)*(k-1)-2;check({t,s},k,l,D);}}check({{0,1,2},{0,1,2},{0,2,4}},8,0,25);cout<<"PASS raw original-grid extension beyond the 2d bound.\n";return 0;}
