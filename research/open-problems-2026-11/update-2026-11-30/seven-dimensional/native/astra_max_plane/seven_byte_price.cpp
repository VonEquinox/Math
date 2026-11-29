#include<cstdint>
extern "C" void seven_price(int n,const uint8_t *a,const int32_t *tbl,int32_t *out){for(int j=0;j<n;j++){int s=0;for(int i=0;i<16;i++)s+=tbl[i*256+a[j*16+i]];out[j]=s;}}
