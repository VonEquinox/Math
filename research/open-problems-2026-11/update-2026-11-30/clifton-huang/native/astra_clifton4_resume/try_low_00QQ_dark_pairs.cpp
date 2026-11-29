#include "low_dark_pair_syndromes.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <array>
int main(int argc,char**argv){
 ldark::init();long long L=0,m=0;
 for(int k=1;k<argc;k++){std::ifstream f(argv[k]);std::string l;
  while(std::getline(f,l))if(l.size()&&isdigit(l[0])){
   std::istringstream g(l);int id,o,mu,rr,eg,yes;long long trash;g>>id>>o>>mu>>rr>>eg>>yes;for(int j=0;j<6;j++)g>>trash;if(!yes)continue;
   std::array<int,7>a,p,n;for(int j=0;j<7;j++){std::string s;g>>s;assert(sscanf(s.c_str(),"%x:%x:%x",&a[j],&p[j],&n[j])==3);}
   ldark::B T[2],U[2];
   for(int j=0;j<2;j++)for(int i=0;i<256;i++){
    int z=ldark::X[j][i],t=0;for(int b=0;b<7;b++)t+=ldark::pc(p[b]&z)-(ldark::pc(p[b])==4&&ldark::pc(n[b])==1?2:1)*ldark::pc(n[b]&z)==1;
    assert(t>=2);
    if(t==2)T[j].set(i);
    if(t==3)U[j].set(i);
   }
   int q=ldark::low_pairs(T[0],U[0],T[1],U[1]);L+=mu;m+=mu*bool(q);printf("%d %d %zu %zu %zu %zu %d\n",id,mu,T[0].count(),U[0].count(),T[1].count(),U[1].count(),q);
  }}
 printf("TOTAL %lld of %lld labeled example profiles\n",m,L);
}
