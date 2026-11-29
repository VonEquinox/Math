#include "private_monomial.hpp"
Exp3 monoTab[960];bool monoZero[960],monoOn=true;long long monoCyc=0,monoOne=0,monoJoint=0,monoSub=0,monoScan=0;bool mPrinted[4]{};
void mRead(){std::ifstream f("original_monomial_values.dat");for(int i=0;i<960;i++){int code;f>>code>>monoTab[i].x>>monoTab[i].y>>monoTab[i].z;monoZero[i]=(code==0);}assert(f);}
void mEx(int what,int h,Exp3 u,int k,const int*acc,int now){static int wt[4]={};if(what!=3||++wt[what]>600)return;mPrinted[what]=true;std::cerr<<"exact private path event "<<what<<" ("<<h/30<<","<<h%30<<") label "<<k<<" path ratio monomial (2,phi,sqrt5) exponents "<<u.x<<","<<u.y<<","<<u.z<<" previous total "<<acc[h]<<"/8192, new "<<now<<" instance "<<typeNow<<" assignment";for(int j=0;j<30;j++)if(chosen[j]>=0)std::cerr<<" "<<j<<":"<<c[chosen[j]];std::cerr<<"\n";}
bool mGate(const std::array<std::vector<int>,11>&pri){if(!monoOn)return true;monoScan++;int add[960]{};bool unit[960]{};for(int k=0;k<11;k++)if(!pri[k].empty()){
 PriDS d;uint32_t rr=0,cc=0;for(int h:pri[k]){int i=h/30,j=h%30;assert(!monoZero[h]);if(!d.force(i,32+j,monoTab[h])){monoCyc++;mEx(0,h,{},k,add,0);return false;}rr|=1u<<i;cc|=1u<<j;}
 for(uint32_t t=rr;t;t&=t-1)d.root(__builtin_ctz(t));for(uint32_t t=cc;t;t&=t-1)d.root(32+__builtin_ctz(t));
 for(uint32_t t=rr;t;t&=t-1){int i=__builtin_ctz(t);for(uint32_t y=cc;y;y&=y-1){int j=__builtin_ctz(y),h=i*30+j;if(d.p[i]!=d.p[32+j])continue;
  Exp3 e=d.off[i]-d.off[32+j]-monoTab[h];int val=monoZero[h]?8193:monoExact(e);if(val>8192){monoOne++;mEx(1,h,e,k,add,val);return false;}if(val==8192)unit[h]=true;
  int old=jointOn?lowerQ[h][k]:0;if(val>old){add[h]+=val-old;if(add[h]+(jointOn?loadQ[h]:0)>8192){monoJoint++;bool sub=!unit[h]&&(!jointOn||*std::max_element(lowerQ[h],lowerQ[h]+11)<8192);monoSub+=sub;mEx(sub?3:2,h,e,k,add,val);return false;}}
 }}}
 return true;}
