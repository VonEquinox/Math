#include <array>
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <climits>
using namespace std;using U=uint64_t;struct __attribute__((packed)) D{U lo,hi;uint16_t base;uint16_t flags;};extern "C" void price(D*w,int n,int*pr,int*best,int*ix,int *pen){int S[16][256]{},fs[32768]{};for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);S[i][m]=S[i][m&(m-1)]+(j?pr[j-1]:0);}for(int m=1;m<32768;m++)fs[m]=fs[m&(m-1)]+pr[127+__builtin_ctz(m)];fill(best,best+65536,INT_MIN);for(int i=0;i<n;i++){auto &v=w[i];U a=v.lo,b=v.hi;int z=S[0][a&255]+S[1][(a>>8)&255]+S[2][(a>>16)&255]+S[3][(a>>24)&255]+S[4][(a>>32)&255]+S[5][(a>>40)&255]+S[6][(a>>48)&255]+S[7][a>>56]+S[8][b&255]+S[9][(b>>8)&255]+S[10][(b>>16)&255]+S[11][(b>>24)&255]+S[12][(b>>32)&255]+S[13][(b>>40)&255]+S[14][(b>>48)&255]+S[15][b>>56]+fs[v.flags];if(v.flags&31)z-=pen[i];auto k=v.base;if(z>best[k])best[k]=z,ix[k]=i;}}
