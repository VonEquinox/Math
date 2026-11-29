#define main not_main_in_driver
#include "enumerate_rank8_43_three_local.cpp"
#undef main
int main(){int q,keep;while(std::cin>>q>>keep){int N[3]={},I[3][16]{};UF f;for(int g=0;g<10;g++)assert(f.unequal(70+2*g,71+2*g));for(int i=0;i<3;i++)for(int j=0;j<q;j++){int l;cin>>l;if(l){int id=i*q+j,pol=(l-1)&1,g=(l-1)/2;I[i][j]=id;N[i]|=1<<j;assert(f.unequal(id,70+2*g+1-pol));}}
 h3cap::Lit o;assert(o.put(70,0,f));int J=N[0]&N[1]&N[2];assert(!J||!(J&(J-1)));bool b=J?t3local::poss1(N,I,f,o,__builtin_ctz((unsigned)J),keep):h3cap::weakPossible(N,I,f,o);cout<<(int)b<<'\n';
 }}
