#include <cstdio>
#include <algorithm>
#include <vector>
#include <cassert>
#include <random>
#include <utility>
#include "locked_sign_capacity43.hpp"
struct TestUF{int a[144],b[144];std::pair<int,int>root(int x){return{a[x],b[x]};}};
int main(){std::mt19937 g(628442);int yes=0,no=0,all=0;
 for(int t=0;t<14000;t++){int p=(t%3==1?10:9),q=(t%3==0?10:9),h=3+g()%(p-2),v=2+g()%9;int r[16]{},c[16]{},d[16]{},e[16]{};TestUF uf;
  for(int i=0;i<=p*q;i++)uf.a[i]=g()%v,uf.b[i]=g()%2;
  int den=20+g()%52;for(int i=0;i<p;i++)for(int j=0;j<q;j++)if(int(g()%100)<den){e[j]++;d[i]++;if(i<h){r[i]|=1<<j;c[j]|=1<<i;}}
  bool z=locked43::ok(h,p,q,r,c,d,e,uf),exp=false;int rm[16]{},cm[16]{};
  for(int i=0;i<h;i++)if(p==9)for(int j=0;j<q;j++)if(r[i]>>j&1)for(int o=0;o<h;o++)if(o!=i&&(r[i]&r[o])==(1<<j))rm[i]|=1<<j;
  for(int i=0;i<h;i++)for(int j=0;j<q;j++)if(q==9&&(r[i]>>j&1))for(int o=0;o<q;o++)if(o!=j&&(c[j]&c[o])==(1<<i)&&(__builtin_popcount((unsigned)c[o])==e[o]||__builtin_popcount((unsigned)c[j])==e[j]))cm[j]|=1<<i;
  for(int a=0;a<(1<<v)&&!exp;a++){
   auto key=[&](int i){return ((a>>uf.a[i])&1)^uf.b[i];};if(key(p*q))continue;bool ok=true;
   for(int i=0;i<h;i++)if(p==9){int pos=0;for(int j=0;j<q;j++)if(rm[i]>>j&1)pos+=key(i*q+j);
    int m=__builtin_popcount((unsigned)rm[i]);if(pos>1||(m==d[i]&&m>=1&&m<=2&&pos!=1))ok=false;}
   for(int j=0;j<q;j++)if(q==9){int pos=0;for(int i=0;i<h;i++)if(cm[j]>>i&1)pos+=key(i*q+j);
    int m=__builtin_popcount((unsigned)cm[j]);if(pos>1||(m==e[j]&&m>=1&&m<=2&&pos!=1))ok=false;}
   if(ok)exp=true;
  }
  assert(z==exp);(z?yes:no)++;all++;
 }printf("PASS %d exact shared-root two-shore random-prefix systems: %d SAT, %d UNSAT, independently compared to full orientation enumeration\n",all,yes,no);}
