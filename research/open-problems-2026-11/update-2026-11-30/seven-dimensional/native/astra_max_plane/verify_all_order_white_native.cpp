#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(auto [k,l]:vector<pair<int,int>>{{6,0},{10,4},{11,5},{12,4},{14,8}})check({{0,1},{0,2}},k,l,(3*k+l+1)/2);for(auto [k,l]:vector<pair<int,int>>{{6,1},{7,0},{8,0},{8,1},{9,1}})check({{0,1},{0,2},{0,3}},k,l,2*k-1);
// An exact r=2 stabilization with intermediate white order; choose d=3,N=1,L=7,ell=1. Here native interpolation independently determines which side of the coarse 2d band is possible (leave as above where theorem decides it).
cout<<"PASS native Boolean exact plateau and planar stable cases.\n";return 0;}
