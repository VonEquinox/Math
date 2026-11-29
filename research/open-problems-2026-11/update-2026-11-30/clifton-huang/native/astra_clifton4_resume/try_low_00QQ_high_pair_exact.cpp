#include "mod4_high_pair_exact.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <array>
int main(int argc,char**argv){
 qpair::init(argv[1]);long long L=0,m=0;
 for(int k=2;k<argc;k++){std::ifstream f(argv[k]);std::string l;
  while(std::getline(f,l))if(l.size()&&isdigit(l[0])){
   std::istringstream g(l);int id,o,mu,rr,eg,yes;long long trash;g>>id>>o>>mu>>rr>>eg>>yes;for(int j=0;j<6;j++)g>>trash;if(!yes)continue;
   std::array<int,7>a,p,n;for(int j=0;j<7;j++){std::string s;g>>s;assert(sscanf(s.c_str(),"%x:%x:%x",&a[j],&p[j],&n[j])==3);}
   qpair::Mask T;int qualified=0;
   for(int i=0;i<256;i++){
    int z=qpair::X[i],t=0,nq=0;for(int j=0;j<7;j++){t+=qpair::pc(p[j]&z)-(qpair::pc(p[j])==4&&qpair::pc(n[j])==1?2:1)*qpair::pc(n[j]&z)==1;nq+=qpair::pc(a[j]&z)&1;}
    assert(t>=3);if(t==3)T.set(i);if(nq==3)qualified++;
   }
   int mode=-1;bool y=qpair::exists(T,mode);L+=mu;m+=mu*y;printf("%d %d %zu %d %d %d\n",id,mu,T.count(),qualified,int(y),mode);
  }}
 printf("TOTAL %lld of %lld labeled example profiles\n",m,L);
}
