/* Native tests for the exact second plateau: tests raw Hasse rows at all nonwhite grid points, followed by all native white derivatives. No formal inverse, grouped determinant or symmetry. */
#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(int N:{2,3}){I t=N==2?I{0,1,3}:I{0,1,2,4};I s=t;for(auto &v:s)v*=2;for(auto [k,l]:vector<pair<int,int>>{{4,0},{5,0},{5,1},{6,1},{6,2},{7,2},{7,3}}){int D=2*N+(N+1)*(k-1)-2;check({t,s},k,l,D);}}
check({{0,1,2},{0,1,2},{0,2,4}},6,0,19);check({{0,1,2},{0,1,2},{0,2,4}},6,1,19);cout<<"PASS original-coordinate second plateau.\n";return 0;}
