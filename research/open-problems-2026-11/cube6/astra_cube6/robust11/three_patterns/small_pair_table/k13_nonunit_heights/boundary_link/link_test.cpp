#include "link_boundary.hpp"
#include <iostream>
#include <set>
#include <map>
#include <tuple>
#include <random>
using namespace LinkBound;using namespace std;
struct K{D d{};U e=0;int h=0;bool operator<(K const&b)const{return make_tuple(d,e,h)<make_tuple(b.d,b.e,b.h);}};
K measure(TT const&x){K k;for(int j=0;j<35;j++)if(x[j]){int s=geom.ts[j];for(int i=0;i<7;i++)if(s>>i&1){k.d[i]+=x[j];for(int l=0;l<i;l++)if((s>>l&1)&&(x[j]&1))k.e^=1u<<geom.ep[i][l];}if((s&3)==3)k.h+=x[j];}return k;}
uint32_t code(TT const&t){uint32_t x=0;for(int j=0;j<35;j++)for(int l=0;l<t[j];l++)x=(x<<6)+j;return x;}
int main(){for(int n=0;n<=4;n++){map<K,set<uint32_t>>tab;TT x{};int N=0;auto f=[&](auto&&self,int lo,int t)->void{if(!t){auto k=measure(x);k.h=0;assert(tab[k].insert(code(x)).second);N++;return;}for(int j=lo;j<35;j++){x[j]++;self(self,j,t-1);x[j]--;}};f(f,0,n);long long outputs=0;for(auto&[k,v]:tab){auto cb=[&](TT const&y){assert(v.erase(code(y))==1);outputs++;};Engine<decltype(cb)> e{cb};e.run(k.d,n,k.e,n);assert(v.empty());}assert(outputs==N);cout<<"PASS exhaustive true triple multisets weight "<<n<<" labelled configurations "<<N<<" distinct boundary inputs "<<tab.size()<<endl;}
mt19937 rng(94991);for(int n:{5,6,8,10,12,14,16,18,19,21,23}){TT x{};for(int i=0;i<n;i++)x[rng()%35]++;K z=measure(x);bool seen=false;long long N=0;auto cb=[&](TT const&v){auto w=measure(v);assert(w.d==z.d&&w.e==z.e&&w.h<=z.h);assert(accumulate(v.begin(),v.end(),0)==n);if(v==x){assert(!seen);seen=true;}N++;};Engine<decltype(cb)> E{cb};E.run(z.d,n,z.e,z.h);assert(seen);cout<<"PASS planted physical weight "<<n<<" exact admissible completions "<<N<<endl;}return 0;}
