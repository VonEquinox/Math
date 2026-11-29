#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;using U=uint64_t;
int main(int argc,char**argv){
 int n=argc>1?stoi(argv[1]):6;
 if(n<1||n>6)return 2;
 const int end=1<<n; int boundA[]={0,1,1,1,2,3,6},boundD[]={0,1,1,2,3,6,14};
 // D is a nonzero binary n by n determinant, |D| <= (n+1)^((n+1)/2)/2^n.
 // Each numerator is a binary determinant with one constant column, bounded by
 // the same formula in dimension n-1 (subtract row 1, then adjust column signs).
 const int M=boundA[n],D=boundD[n]; set<U> traces;int orbs=0;array<int,6>a{};int inv[17]={};
 for(int i=1;i<17;i++)for(int j=1;j<17;j++)if(i*j%17==1)inv[i]=j;
 for(int d=1;d<=D;d++){
  auto rec=[&](auto&&self,int i,int lo)->void{
   if(i<n){for(int j=lo;j<=M;j++){a[i]=j;self(self,i+1,j);}return;}
   int g=d;for(int j=0;j<n;j++)g=gcd(g,a[j]);if(g!=1)return;
   int mat[6][6]={},rank=0,sum[64]={};U sec=0;
   for(int h=1;h<end;h++){sum[h]=sum[h&(h-1)]+a[__builtin_ctz(h)];if(sum[h]==d)sec|=1ull<<(h-1);}
   if(__builtin_popcountll(sec)<n)return;
   U w=sec;
   while(w&&rank<n){int v[6]={}, h=__builtin_ctzll(w)+1;w&=w-1;
    for(int j=0;j<n;j++)v[j]=(h>>j)&1;
    for(int j=0;j<n;j++)if(v[j]){
     if(!mat[j][j]){int u=inv[v[j]];for(int k=j;k<n;k++)mat[j][k]=v[k]*u%17;rank++;break;}
     int t=v[j];for(int k=j;k<n;k++)v[k]=(v[k]+17*17-t*mat[j][k])%17;
    }
   }
   if(rank<n)return;orbs++;
   // One maximal orbit. Record exact primitive normal beside its base trace.
   cout<<d;for(int i=0;i<n;i++)cout<<" "<<a[i];cout<<" "<<sec<<"\n";
   do{U z=0;int sums[64]={};for(int h=1;h<end;h++){sums[h]=sums[h&(h-1)]+a[__builtin_ctz(h)];if(sums[h]==d)z|=1ull<<(h-1);}traces.insert(z);}while(next_permutation(a.begin(),a.begin()+n));
  };rec(rec,0,-M);
 }
 cerr<<"n="<<n<<" maximal_orbits="<<orbs<<" traces="<<traces.size()<<endl;
 if(argc>2){ofstream f(argv[2]);for(auto w:traces)f<<w<<"\n";}
}
