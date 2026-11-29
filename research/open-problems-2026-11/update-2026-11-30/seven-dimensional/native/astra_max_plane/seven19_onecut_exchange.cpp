// Given fixed and candidate real original traces, test whether two can be
// dominated by one prohibited new cut + one arbitrary true affine plane.
// All rank- and consistency tests modulo 127 are exact for <=8-square 0/1
// systems: bordered Hadamard gives bound 9^(9/2)/2^8 < 127.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
using namespace std;
using u64=uint64_t;
using U=__uint128_t;
using A=array<int,8>;
struct Basis{
 array<A,7>B{};
 unsigned used=0;bool ok=true;
};
static array<int,127> inv{};
static array<A,128> point{};
static array<U,28> cuts{};
static bool ready=false;
static void init(){
 if(ready)return;ready=true;
 for(int n=1;n<127;n++)for(int i=1;i<127;i++)if(n*i%127==1){inv[n]=i;break;}
 for(int s=1;s<128;s++){for(int j=0;j<7;j++)point[s][j]=s>>j&1;point[s][7]=1;}
 int e=0;
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){for(int s=1;s<128;s++)if((s>>i^s>>j)&1)cuts[e]|=U(1)<<s;e++;}
 assert(e==28);
}
static void addset(Basis&b,U q){
 while(q&&b.ok){
  u64 x=u64(q);unsigned s=x?__builtin_ctzll(x):64+__builtin_ctzll(u64(q>>64));
  q^=U(1)<<s;A a=point[s];bool done=false;
  for(int j=0;j<7;j++)if(a[j]){
   int k=a[j];
   if(!(b.used>>j&1)){
    for(int r=j;r<8;r++)a[r]=a[r]*inv[k]%127;
    b.B[j]=a;b.used|=1<<j;done=true;break;
   }
   for(int r=j;r<8;r++){int z=a[r]-k*b.B[j][r];z%=127;if(z<0)z+=127;a[r]=z;}
  }
  if(!done&&a[7])b.ok=false;
 }
}
extern "C" void check_pairs(int n,const u64*fixed,int m,const u64*all,unsigned forbidden,int*result){
 init();vector<array<Basis,28>> bases(n);vector<U> H(n);
 for(int i=0;i<n;i++){H[i]=U(fixed[2*i])|(U(fixed[2*i+1])<<64);for(int e=0;e<28;e++)if(forbidden>>e&1)addset(bases[i][e],H[i]&~cuts[e]);}
 for(int j=0;j<m;j++){
  U h=U(all[2*j])|(U(all[2*j+1])<<64);int code=-1;
  for(int i=0;i<n&&code<0;i++)for(int e=0;e<28;e++)if(forbidden>>e&1){
   const U c=cuts[e];U both=h&H[i];
   if(both&~c)continue;
   Basis b=bases[i][e];if(!b.ok)continue;
   if(b.used==127){
    // The complement-of-cut part of H already pins the same plane H.
    if(!(h&~c)){code=28*i+e;break;}
    continue;
   }
   addset(b,(h&~c)|both);
   if(b.ok){code=28*i+e;break;}
  }
  result[j]=code;
 }
}
