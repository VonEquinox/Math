// Catalogue and exact pricing of the six completely nonresponding original native sheets. Masks represent 127 real points and all 10 actual double-fold cut supplies. A temporary raw file can always be regenerated from sorted rational coefficient rows.
#include <cstdint>
#include <array>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
using namespace std;using U=uint64_t;using W=array<int,8>;struct __attribute__((packed)) D{U a,b;unsigned short bits;};using B=array<U,2>;static const D*P;static int N;extern "C" int load(const char*fn){int fd=open(fn,O_RDONLY);struct stat st{};assert(fd>=0&&!fstat(fd,&st)&&!(st.st_size%sizeof(D)));P=(D*)mmap(0,st.st_size,PROT_READ,MAP_PRIVATE,fd,0);assert(P!=MAP_FAILED);return N=st.st_size/sizeof(D);}extern "C" void getrows(int n,const int*ids,unsigned char*y){for(int i=0;i<n;i++){int j=ids[i];assert(j>=0&&j<N);auto&h=P[j];for(int s=1;s<128;s++)*y++=((s<64?h.a:h.b)>>(s%64))&1;for(int q=0;q<10;q++)*y++=(h.bits>>q)&1;}} extern "C" void prices(const int*y,int nb,int*idx,int*best){int lut[16][256]{};for(int i=0;i<16;i++)for(int b=1;b<256;b++){int j=8*i+__builtin_ctz(b);lut[i][b]=lut[i][b&(b-1)]+(j?y[j-1]:0);}int f[1024]{};for(int j=1;j<1024;j++)f[j]=f[j&(j-1)]+y[127+__builtin_ctz(j)];for(int x=0;x<nb;x++){int M=-1,a=N*(int64_t)x/nb,b=N*(int64_t)(x+1)/nb,jj=a;for(int i=a;i<b;i++){int s=f[P[i].bits];const unsigned char*u=(const unsigned char*)&P[i];for(int j=0;j<16;j++)s+=lut[j][u[j]];if(s>M)M=s,jj=i;}idx[x]=jj;best[x]=M;}}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]);ofstream o(av[2],ios::binary);int n,nf;f>>n>>nf;vector<B>F(nf),ff(15);for(auto&v:F)f>>v[0]>>v[1];for(auto&v:ff)f>>v[0]>>v[1];int nn=0;for(int t=0;t<n;t++){int sig,d;W a;f>>sig>>d;for(int&v:a)f>>v;assert(is_sorted(a.begin(),a.end()));do{int v[128]{};D b{};for(int j=1;j<128;j++){v[j]=v[j&(j-1)]+a[__builtin_ctz(j)];if(v[j]==d){if(j<64)b.a|=1ULL<<j;else b.b|=1ULL<<(j-64);}}bool ok=true;for(auto h:F)if(!((b.a&h[0])||(b.b&h[1]))){ok=false;break;}if(!ok)continue;for(int i=0;i<15;i++){int c=__builtin_popcountll(b.a&ff[i][0])+__builtin_popcountll(b.b&ff[i][1]);/* Intentionally allow previously nonresponding sheets to enlarge into true cuts: this is safe even for unnormalized covers. */if(i>=5&&c==16)b.bits|=1<<(i-5);}if(ok){o.write((const char*)&b,sizeof(b));nn++;}}while(next_permutation(a.begin(),a.end()));}cout<<"actual seven-dimensional original native raw sheets (single-fold cuts allowed on enlarging) "<<nn<<endl;}
