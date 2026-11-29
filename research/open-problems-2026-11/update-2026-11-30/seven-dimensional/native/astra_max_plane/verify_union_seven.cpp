/* Exact independent search on the 127 actual n=7 cube vertices; no prior union masks
   or input disk files. An orbit is marked by the seven adjacent label swaps. */
#include <iostream>
#include <vector>
#include <array>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cstdint>
using namespace std;using U=uint64_t;
struct B{U l,h;bool operator==(B b)const{return l==b.l&&h==b.h;}};
B operator|(B a,B b){return {a.l|b.l,a.h|b.h};}
bool inside(B a,B v){return !(a.l&~v.l)&&!(a.h&~v.h);}
struct H{size_t operator()(B v)const{U a=v.l*11400714819323198485ull,b=v.h*14029467366897019727ull; a^=a>>29;b^=b>>33;return a^(b*1609587929392839161ull);}};
int nbits(int s){return __builtin_popcount(s);}
B bit(int at){return at<64? B{1ull<<at,0}: B{0,1ull<<(at-64)};}
vector<B> F;B sl{};int cn[8]={0,7,21,35,35,21,7,1}; int wt[16][256];B pm[7][16][256];int rho[8];
void forms(int i,int remain){
 if(i<7){for(rho[i]=0;rho[i]<=remain;++rho[i])forms(i+1,remain-rho[i]);return;}
 rho[i]=remain;B v{};
 for(int s=1;s<128;++s){int z=0;for(int a=0;a<7;++a)if((s>>a)&1)z+=rho[a];if(z==nbits(s)-1)v=v|bit(s-1);}
 F.push_back(v);
}
int weight(B a){int w=0;for(int i=0;i<8;i++){w+=wt[i][(a.l>>(i*8))&255]+wt[i+8][(a.h>>(i*8))&255];}return w;}
B perm(B a,int h){B r{};for(int i=0;i<8;++i)r=r|pm[h][i][(a.l>>(8*i))&255]|pm[h][i+8][(a.h>>(8*i))&255];return r;}
int main(int argc,char**argv){int limit=argc>1?atoi(argv[1]):7200;
 for(int s=1;s<128;++s){int at=s-1,chunk=at/8,b=1<<(at%8),ss=nbits(s); if(ss==1||ss==7)sl=sl|bit(at);
 for(int v=0;v<256;++v)if(v&b)wt[chunk][v]+=5040/(ss*cn[ss]);
 for(int h=0;h<7;++h){int t=s;if(((s>>h)^(s>>(h+1)))&1)t^=(3<<h); if(t&128)t^=255;
 for(int v=0;v<256;++v)if(v&b)pm[h][chunk][v]=pm[h][chunk][v]|bit(t-1);}
 }
 forms(0,6);unordered_set<B,H> uf(F.begin(),F.end());assert(uf.size()==1716);for(B f:F)assert(weight(f)==5040);
 unordered_set<B,H> seen;seen.reserve(limit<=7200?1000000:2500000);seen.insert({0,0});
 vector<B> reps(1,B{0,0}),orb;map<int,int> mx,miss,counts;vector<int> cert(1717,10000000);
 for(size_t j=0;j<reps.size();++j){B r=reps[j];int fcount=0,w=weight(r);for(B f:F){if(inside(f,r)){++fcount;continue;}B v=r|f;if(weight(v)>limit||!seen.insert(v).second)continue;
 reps.push_back(v);orb.clear();orb.push_back(v);
 for(size_t k=0;k<orb.size();++k){B d=orb[k];for(int gen=0;gen<7;++gen){B e=perm(d,gen);if(seen.insert(e).second)orb.push_back(e);}}
 }++counts[w];mx[w]=max(mx[w],fcount);if(!inside(sl,r))miss[w]=max(miss[w],fcount);for(int i=1;i<=fcount;++i)cert[i]=min(cert[i],w);
 }
 cout<<"threshold "<<limit<<" unit planes "<<F.size()<<" distinct orbit reps "<<reps.size()<<" labeled unions "<<seen.size()<<"\n";
 int maxMiss=0;for(auto [w,f]:miss)maxMiss=max(maxMiss,f);cout<<"missing at least one singleton: max "<<maxMiss<<"\n";
 int m=0;for(auto [w,f]:mx){if(f>m)cout<<"first weight "<<w<<" supports q "<<m+1<<".."<<f<<"; orbit count at weight "<<counts[w]<<"\n";m=max(m,f);}
 if(limit==7200){assert(reps.size()==958&&seen.size()==774667&&maxMiss==15&&m==36);assert(counts[6984]==20&&counts[7020]==10);for(int i=16;i<=20;++i)assert(cert[i]==6984);for(int i=21;i<=36;++i)assert(cert[i]==7020);}
}
