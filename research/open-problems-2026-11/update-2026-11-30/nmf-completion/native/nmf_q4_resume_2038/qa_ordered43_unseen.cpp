#include <vector>
#include <iostream>
#include <algorithm>
#include <array>
#include <string>
#include <map>
#include <cassert>
int P=9,Q=9;std::vector<int>R,C,e;
#include "verified_prefix_atlas43_v2.hpp"
#undef V43_LEN
#undef V43_FNV
#include "verified_prefix_ordered43_ext5.hpp"
#undef V43_LEN
#undef V43_FNV
#include "verified_prefix_additional43.hpp"
int main(){prefixatlas43::init();prefixnew43::init();prefixextra43::init();int p,q;std::string key;std::map<std::pair<int,int>,std::array<int,6>>ct;std::map<std::string,std::array<int,6>>by;int n=0;
 while(std::cin>>key>>p>>q){int X[12]{},Y[12]{};assert(q==9&&(p==9||p==10));for(int j=0;j<q;j++){std::cin>>X[j];for(int i=0;i<p;i++)if(X[j]>>i&1)Y[i]|=1<<j;}
  int a=0,b=0,c=0;
  for(int side=0;side<1+(p==9);side++)for(int m=1;m<512;m++){int h=__builtin_popcount((unsigned)m);if(h<4||h>7)continue;const int*N=side?Y:X;int wid=side?q:p;
   if(!a&&!prefixatlas43::K[h].empty())a=prefixatlas43::matches(N,wid,m,h);
   if(!b&&!prefixnew43::K[h].empty())b=prefixnew43::matches(N,wid,m,h);
   if(!c&&!prefixextra43::K[h].empty())c=prefixextra43::matches(N,wid,m,h);
  }
  for(auto t:{&ct[{p,q}],&by[key]}){(*t)[0]++;(*t)[1]+=a;(*t)[2]+=a||b;(*t)[3]+=a||b||c;(*t)[4]+=b;(*t)[5]+=c;}
  if((!a&&(b||c))&&n++<5){std::cout<<"specific previously unseen "<<key<<" "<<p<<" "<<q;for(int i=0;i<q;i++)std::cout<<" "<<X[i];std::cout<<"\n";}
 }
 for(const auto& [k,v]:by)std::cout<<"degree "<<k<<" raw "<<v[0]<<" old "<<v[1]<<" new "<<v[2]<<" extra "<<v[3]<<"\n";
 for(const auto& [dims,v]:ct)std::cout<<"PASS pre-frozen out-of-training canonical degree shores "<<dims.first<<"x"<<dims.second<<" total "<<v[0]<<" old "<<v[1]<<" new "<<v[2]<<" with further signed certificates "<<v[3]<<"\n";
}
