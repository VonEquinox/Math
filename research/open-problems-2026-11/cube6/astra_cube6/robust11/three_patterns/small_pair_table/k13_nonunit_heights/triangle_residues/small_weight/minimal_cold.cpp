// Standalone, exact, no inputs or external solver: all native unit rows at n=4, all multisets through weight six, and decompositions at degree 2m+m to certify the first degree of a 2,3 semigroup hole. Coordinates have base16, so no cross-coordinate carry (at most9).
#include <array>
#include <vector>
#include <algorithm>
#include <unordered_set>
#include <map>
#include <cassert>
#include <cstdint>
#include <iostream>
using U=uint64_t;
std::vector<U> C;std::vector<std::array<int,15>>P;
template<class F>void enumrow3(int at,int rem,std::array<int,5>&a,F&f){if(at==4){a[at]=rem;f(a);return;}for(int i=0;i<=rem;i++){a[at]=i;enumrow3(at+1,rem-i,a,f);}}
template<class F>void sums(int n,int lo,U s,F&f){if(!n){f(s);return;}for(int j=lo;j<35;j++)sums(n-1,j,s+C[j],f);}
U can(U s){U out=s;for(auto&p:P){U z=0;for(int j=0;j<15;j++)z|=(s>>(4*j)&15)<<(4*p[j]);out=std::min(out,z);}return out;}
int main(){std::array<int,5>a{};auto f=[](auto&r){U v=0;for(int S=1;S<16;S++){int n=0;for(int i=0;i<5;i++)if(S>>i&1)n+=1-r[i];if(n==1)v|=U(1)<<(4*S-4);}C.push_back(v);};enumrow3(0,3,a,f);std::unordered_set<U>X(C.begin(),C.end());assert(X.size()==35);
 std::array<int,5>q{0,1,2,3,4};do{std::array<int,15>p{};for(int s=1;s<16;s++){int z=0;for(int i=0;i<5;i++)if((s>>i)&1)z|=1<<q[i];p[s-1]=std::min(z,31^z)-1;}P.push_back(p);}while(std::next_permutation(q.begin(),q.end()));assert(P.size()==120);
 U wanted=0;for(int s=1;s<16;s++){int h=__builtin_popcount(unsigned(s))==1?2:s==14?0:1;wanted|=U(h)<<(4*s-4);}
 for(int m=1;m<=3;m++){std::unordered_set<U> sm,holes;std::map<U,int> classes;auto ff=[&](U z){sm.insert(z);};sums(m,0,0,ff);long long leaves=0;auto dd=[&](U z){leaves++;if(!(z&UINT64_C(0x111111111111111))&&!sm.count(z>>1))holes.insert(z>>1);};sums(2*m,0,0,dd);
 for(U z:holes)classes[can(z)]++;std::vector<U>g;std::vector<int>n;std::vector<bool>yes;for(auto c:classes){g.push_back(c.first);n.push_back(c.second);yes.push_back(false);}auto t=[&](U z){for(int i=0;i<g.size();i++)if(!yes[i]&&3*g[i]>=z&&sm.count(3*g[i]-z)){yes[i]=true;}};sums(2*m,0,0,t);
 int a0=0,b0=0;for(int i=0;i<g.size();i++)if(yes[i]){assert(g[i]==can(wanted));a0++;b0+=n[i];}std::cout<<"M="<<m<<" direct2m multisets "<<leaves<<" true single sums "<<sm.size()<<" doubled native holes "<<holes.size()<<" orbits "<<classes.size()<<" admit triple orbit "<<a0<<" labelled "<<b0<<std::endl;
 if(m==1)assert(leaves==630&&holes.empty());if(m==2)assert(leaves==73815&&holes.size()==15&&classes.size()==1&&!a0);if(m==3)assert(leaves==3838380&&holes.size()==500&&classes.size()==11&&a0==1&&b0==20);}
 return 0;}
