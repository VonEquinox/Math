#include <algorithm>
#include <functional>
#include <cassert>
#include <cstdio>
#include <random>
#include "joint_future43.hpp"
int main(){std::mt19937 rng(436557);int real=0,checked=0,art=0,dead=0;
 for(int rep=0;rep<150000;rep++){int p=3+rng()%9,q=3+rng()%9,den=24+rng()%54;int r[16]{},d[16]{},e[16]{};for(int i=0;i<p;i++)for(int j=0;j<q;j++)if(int(rng()%100)<den){r[i]|=1<<j;d[i]++;e[j]++;}
 int c[16]{};for(int i=0;i<p;i++)for(int j=0;j<q;j++)c[j]|=(r[i]>>j&1)<<i;
 bool ok=1;for(int i=0;i<p;i++)for(int k=0;k<i;k++)if(!(r[i]&r[k]))ok=0;
 for(int i=0;i<q;i++)for(int k=0;k<i;k++)if(!(c[i]&c[k]))ok=0;
 int h=1+rng()%(p-1);for(int j=0;j<q;j++)c[j]&=(1<<h)-1;
 bool pass=jointfuture::test(h,p,q,r,c,d,e);if(ok){real++;assert(pass);}checked++;
 // Independent exhaustive suffix for random tiny prefixes; intentionally scramble the final degrees to include infeasible cases.
 if(p<=6&&q<=6&&p-h<=3&&rep%4==0){for(int j=0;j<q;j++)e[j]=__builtin_popcount((unsigned)c[j])+rng()%(p-h+1);for(int i=h;i<p;i++)d[i]=1+rng()%q;
   bool says=jointfuture::test(h,p,q,r,c,d,e);bool exists=false;
   auto search=[&](auto&&self,int i)->void{if(exists)return;if(i==p){int cc[16]{};for(int j=0;j<q;j++){for(int k=0;k<p;k++)cc[j]|=((r[k]>>j)&1)<<k;if(__builtin_popcount((unsigned)cc[j])!=e[j])return;}
   for(int j=0;j<q;j++)for(int k=0;k<j;k++)if(!(cc[j]&cc[k]))return;for(int j=0;j<p;j++)for(int k=0;k<j;k++)if(!(r[j]&r[k]))return;exists=true;return;}
    for(int z=0;z<(1<<q);z++)if(__builtin_popcount((unsigned)z)==d[i]){r[i]=z;self(self,i+1);}
   };search(search,h);assert(!exists||says);art++;dead+=!says;
 }
 }printf("PASS real fully pair-intersecting witnesses %d of %d prefixes; %d independent exhaustively enumerated tiny suffixes, %d sound rejections\n",real,checked,art,dead);}
