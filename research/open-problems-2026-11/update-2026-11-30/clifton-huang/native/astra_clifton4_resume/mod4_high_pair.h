#ifndef MOD4_HIGH_PAIR_H
#define MOD4_HIGH_PAIR_H
#include <array>
#include <vector>
#include <bitset>
#include <map>
#include <set>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <cassert>
namespace qpair {
typedef std::bitset<256> Mask;
const int P=15,Q=63,J=48,C=0x82c,Prime=10000019,MAX=30;
int pc(int n){return __builtin_popcount((unsigned)n);}
std::vector<int> X;
std::vector<std::pair<int,Mask>> Pairs;
std::set<std::array<int,12>> Templates;
int dimension=12;
long long ntest=0,npass=0,nranktest=0,fulln=0;
int mod(long long x){x%=Prime;if(x<0)x+=Prime;return x;}
int inv(int x){int r=1;for(int p=Prime-2;p;p>>=1){if(p&1)r=mod((long long)r*x);x=mod((long long)x*x);}return r;}
struct System{
 int A[12][13]={},rank=0;
 bool impose(int x,int y){
  int r[13];for(int i=0;i<12;i++)r[i]=(x>>i)&1;r[12]=y;
  for(int j=0;j<12;j++)if(r[j]){
   if(!A[j][j]){std::copy(r+j,r+13,A[j]+j);rank++;return true;}
   int p=A[j][j],a=r[j];
   for(int k=j+1;k<=12;k++)r[k]=mod((long long)p*r[k]-(long long)a*A[j][k]);
   r[j]=0;
  }
  return !r[12];
 }
 bool fullok(int s,Mask M){
  if(rank<12)return true;
  fulln++;
  std::array<int,12> a;
  for(int j=11;j>=0;j--){long long r=A[j][12];for(int k=j+1;k<12;k++)r-=(long long)A[j][k]*a[k];
   int v=mod((long long)mod(r)*inv(A[j][j]));if(v>Prime/2)v-=Prime;
   if(v>MAX||v<-MAX||((v-(Q>>j&1)-2*(s>>j&1))&3))return false;
   a[j]=v;}
  if(!Templates.empty()){auto u=a;std::sort(u.begin(),u.end());if(!Templates.count(u))return false;}
  int sum=0;for(int v:a)sum+=v;if(sum!=8)return false;
  for(int j=0;j<256;j++)if(M[j]){int y=0;for(int i=X[j];i;i&=i-1)y+=a[__builtin_ctz(i)];if(y!=4)return false;}
  return true;
 }
};
std::map<std::array<unsigned long long,4>,int> Cache;
std::array<unsigned long long,4> code(Mask x){std::array<unsigned long long,4> v{};for(int i=x._Find_first();i<256;i=x._Find_next(i))v[i>>6]|=1ull<<(i&63);return v;}
bool exists(Mask T,int&passed){
 ntest++;passed=0;auto k=code(T);auto a=Cache.find(k);if(a!=Cache.end()){passed=a->second;return passed>0;}
 for(const auto&[s,mask]:Pairs){
  Mask U=T&mask,V=T&~mask;System M,N;assert(M.impose(4095,8)&&N.impose(4095,8));
  bool ok=true;
  for(int a=U._Find_first();a<256;a=U._Find_next(a))if(!M.impose(X[a],4)){ok=false;break;}
  if(!ok)continue;
  for(int a=V._Find_first();a<256;a=V._Find_next(a))if(!N.impose(X[a],4)){ok=false;break;}
  if(!ok)continue;
  nranktest++;
  if(M.fullok(s,U)&&N.fullok(s^J,V)){passed=s+1;break;}
 }
 if(Cache.size()>300000)Cache.clear();
 Cache[k]=passed;
 if(passed)npass++;
 return passed>0;
}
void init(const char*fn){
 if(fn){
  std::ifstream f(fn);assert(f.good());int w,d;
  while(f>>w>>d){assert(d==4);std::array<int,12>a;for(int&v:a){f>>v;assert(-MAX<=v&&v<=MAX);}
   assert(Templates.insert(a).second);}
  assert(Templates.size()==13068);
 }
 for(int x=1;x<2048;x++)if((pc(x&P)&1)&&!(pc(x&Q)&1)&&(pc(x&C)&1))X.push_back(x);
 assert(X.size()==256);
 for(int s=0;s<4096;s++)if((pc(s)&1)&&s<(s^J)){
  Mask U;
  for(int j=0;j<256;j++){int x=X[j];if(((pc(x&Q)+2*pc(x&s))&3)==0)U.set(j);}
  Pairs.emplace_back(s,U);
 }
 assert(Pairs.size()==1024);
}
}
#endif
