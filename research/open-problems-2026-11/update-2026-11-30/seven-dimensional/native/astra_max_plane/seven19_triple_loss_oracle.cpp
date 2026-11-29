#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <climits>
using namespace std;using U=uint64_t;struct D{U a,b;int32_t sig,base,trig,off;int16_t v[9],pad[3];};static_assert(sizeof(D)==56);
extern "C" int price(D*w,int n,int*pr,int*best,int*ix){int S[16][256]{};for(int i=0;i<16;i++)for(int m=1;m<256;m++){int j=8*i+__builtin_ctz(m);S[i][m]=S[i][m&(m-1)]+(j?pr[j-1]:0);}fill(best,best+65536,INT_MIN);for(int i=0;i<n;i++){auto &v=w[i];U a=v.a,b=v.b;int z=S[0][a&255]+ S[1][(a>>8)&255]+ S[2][(a>>16)&255]+ S[3][(a>>24)&255]+ S[4][(a>>32)&255]+ S[5][(a>>40)&255]+ S[6][(a>>48)&255]+ S[7][a>>56]+S[8][b&255]+S[9][(b>>8)&255]+S[10][(b>>16)&255]+S[11][(b>>24)&255]+S[12][(b>>32)&255]+S[13][(b>>40)&255]+S[14][(b>>48)&255]+S[15][b>>56];if(v.trig>=0)z+=pr[127+v.trig];if(v.off&1)z+=pr[130];if(v.off&2)z+=pr[131];if(z>best[v.base])best[v.base]=z,ix[v.base]=i;}return 0;}
