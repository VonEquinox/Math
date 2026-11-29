/* Test the four supporting inequalities on all 223559 original labelled real maximal hyperplane traces, via their six-coordinate form directly. This file uses neither the primal orbit solver nor its 1517-signature reduction. */
#include <bits/stdc++.h>
using namespace std;using A=array<int,8>;
int main(int ac,char**av){ifstream f(av[1]);int n=0,d,types=0;array<int,6>a;unsigned long long cut;
 A z1{10,2,1,10,2,1,1,2},z2{18,3,1,0,6,3,0,24},z3{24,9,5,0,0,3,0,48},z4{0,0,0,0,0,0,0,1};vector<A>Q{z1,z2,z3,z4};int den[]{60,120,168,1},mx[4]{},eq[4]{},cl[64];map<pair<int,int>,int>I{{{0,1},0},{{0,2},1},{{0,3},2},{{1,0},3},{{1,1},4},{{1,2},5},{{2,1},6},{{2,0},7}};
 for(int s=1;s<64;s++){int u=__builtin_popcount((unsigned)s)>3?127^s:s;cl[s]=I.at({__builtin_popcount((unsigned)u&3u),__builtin_popcount((unsigned)u>>2)});}
 while(f>>d){for(auto&v:a)f>>v;f>>cut;types++;do{A counts{};int sum[64]{};for(int s=1;s<64;s++){sum[s]=sum[s&(s-1)]+a[__builtin_ctz((unsigned)s)];if(sum[s]==d)counts[cl[s]]++;}for(int i=0;i<4;i++){int val=inner_product(counts.begin(),counts.end(),Q[i].begin(),0);assert(val<=den[i]);mx[i]=max(mx[i],val);eq[i]+=val==den[i];}n++;}while(next_permutation(a.begin(),a.end()));}
 assert(n==223559&&types==1052);for(int i=0;i<4;i++){assert(mx[i]==den[i]);cout<<"dual "<<i+1<<" true maxima "<<mx[i]<<'/'<<den[i]<<" equality sheets "<<eq[i]<<'/'<<n<<endl;}return 0;}
