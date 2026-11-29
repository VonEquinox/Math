#include <vector>
#include <iostream>
#include <algorithm>
#include <random>
#include <cassert>
int P,Q;std::vector<int>R,C,d,e;
#include "verified_prefix_atlas43_v2.hpp"
#undef V43_LEN
#undef V43_FNV
#include "verified_prefix_ordered43_ext5.hpp"
#include "fast_ordered_lookup43.hpp"
int main(){prefixatlas43::init();prefixnew43::init();for(int t=4;t<=7;t++)for(int a=0;a<2;a++){auto &v=a?prefixatlas43::D[t]:prefixatlas43::K[t];auto &u=a?prefixnew43::D[t]:prefixnew43::K[t];v.insert(v.end(),u.begin(),u.end());sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());}
orderfast43::index();std::mt19937 rng(462376);long long n=0,pst=0,hits=0,neg=0;for(int loop=0;loop<480;loop++){
 P=9+rng()%2;Q=9;int whole[11]{},wc[11]{};d.assign(P,0);e.assign(Q,0);
 for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(rng()%9<5){whole[i]|=1<<j;wc[j]|=1<<i;d[i]++;e[j]++;}orderfast43::setup();R.assign(P,0);C.assign(Q,0);
 for(int h=4;h<=P;h++){
 for(int i=0;i<P;i++)R[i]=i<h?whole[i]:rng()%512;for(int j=0;j<Q;j++)C[j]=wc[j]&((1<<h)-1);
 int sat=0;for(int j=0;j<Q;j++)if(e[j]&&__builtin_popcount((unsigned)C[j])==e[j])sat|=1<<j;
 for(int s=0;s<2;s++){if((s?Q:P)!=9)continue;int ready=s?sat:(1<<h)-1,fr=s?sat&R[h-1]:1<<(h-1),count=s?h:Q;for(int num=0;num<2;num++){bool check=false;for(int a:orderfast43::side[s].list[ready]){auto&v=orderfast43::side[s].ent[a];bool f=orderfast43::matches(v,s?R.data():C.data(),count);bool v0=prefixatlas43::matches(s?C.data():R.data(),s?P:Q,v.sub,v.n);assert(v0==f);n++;hits+=f;neg+=!f;if(((v.n>=7||__builtin_popcount((unsigned)ready)<=v.n+1)!=bool(num))&&(v.sub&fr))check|=f;}assert(check==orderfast43::arm(s,ready,fr,s?R.data():C.data(),count,num));pst++;}}
 }}std::cout<<"PASS direct row/column incidence including stale unformed rows, both early and late policies "<<pst<<" all actual cached keys "<<n<<" true "<<hits<<" false "<<neg<<"\n";}
