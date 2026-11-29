#ifndef Q_PAIR_JOINT_CAPACITY_H
#define Q_PAIR_JOINT_CAPACITY_H
// Central 00QQ solvable Q high pair on the critical true 3-good set, jointly budgeted with the P pair and all low lines.
#include <array>
#include <vector>
#include <bitset>
#include <map>
#include <set>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cstdint>
namespace qjoint {
using A12=std::array<int,12>;using Buck=std::array<int,8>;using Mask=std::bitset<256>;
const int P=15,Q=63,J=48,C=0x82c,Prime=10000019,MAX=30,Demand=2810576;
const int BAD=-100000000;
int pc(int n){return __builtin_popcount((unsigned)n);}
std::vector<int> X,possible[4];std::vector<std::pair<int,Mask>> Pairs;
std::map<A12,int> Temp;
long long ntest=0,npass=0,nranktest=0,solcalls=0;
int hp[5][9],low0[5][9],lc[3][4096],lo4[4096],LT[8];
std::vector<std::pair<int,int>> Cfits[2];
inline int mod(long long x){x%=Prime;if(x<0)x+=Prime;return x;}
inline int inv(int x){int r=1;for(int p=Prime-2;p;p>>=1){if(p&1)r=mod((long long)r*x);x=mod((long long)x*x);}return r;}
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
 void exactvalues(int s,Mask M,std::vector<std::pair<int,int>>&out){
  out.clear();int fidx[12],num=0;for(int j=0;j<12;j++)fidx[j]=A[j][j]?-1:num++;
  assert(num<=6);
  int R[12][13]={};A12 a{};int rem[12];std::array<int,4096>vintage;vintage.fill(BAD);
  for(int i=0;i<12;i++)rem[i]=(Q>>i&1)+2*(s>>i&1);
  for(int j=11;j>=0;j--){
   if(fidx[j]>=0){R[j][fidx[j]]=1;continue;}
   int iv=inv(A[j][j]);
   for(int k=0;k<=num;k++){
    long long v=k==num?A[j][12]:0;for(int h=j+1;h<12;h++)v-=(long long)A[j][h]*R[h][k];
    R[j][k]=mod((long long)mod(v)*iv);
   }
  }
  int fcol[12];std::vector<int>when[13];for(int j=0;j<12;j++){
   if(fidx[j]>=0)fcol[fidx[j]]=j;
   int k=num;while(k&&R[j][k-1]==0)k--;
   when[k].push_back(j);
  }
  int f[12]={};auto step=[&](auto&&step,int k)->void{
   for(int j:when[k]){
    long long z=R[j][num];for(int t=0;t<k;t++)z+=(long long)f[t]*R[j][t];
    int r=mod(z);if(r>Prime/2)r-=Prime;
    if(r>MAX||r<-MAX||((r-rem[j])&3))return;
    a[j]=r;
   }
   if(k<num){for(int v:possible[rem[fcol[k]]]){f[k]=v;step(step,k+1);}return;}
   auto u=a;std::sort(u.begin(),u.end());auto it=Temp.find(u);if(it==Temp.end())return;
   int sum=0,z=0;for(int j=0;j<12;j++)sum+=a[j],z|=((a[j]+1024)>>2&1)<<j;
   if(sum!=8)return;
   for(int j=M._Find_first();j<256;j=M._Find_next(j)){int y=0;for(int i=X[j];i;i&=i-1)y+=a[__builtin_ctz(i)];if(y!=4)return;}
   vintage[z]=std::max(vintage[z],it->second);
  };step(step,0);
  for(int k=0;k<4096;k++)if(vintage[k]>0)out.emplace_back(k,vintage[k]);
 }
};
struct Key{std::array<unsigned long long,4>a{};int h=0,w=0;bool operator<(const Key&b)const{return std::tie(a,h,w)<std::tie(b.a,b.h,b.w);}};
std::map<Key,int> Cache;
Key code(Mask T,int h,int w){Key z;for(int i=T._Find_first();i<256;i=T._Find_next(i))z.a[i>>6]|=1ull<<(i&63);z.h=h;z.w=w;return z;}
bool exists(Mask T,int h,int wg,int&passed){
 ntest++;passed=0;auto k=code(T,h,wg);auto a=Cache.find(k);
 if(a!=Cache.end()){passed=a->second;return passed>0;}
 for(const auto&[s,mask]:Pairs){
  Mask U=T&mask,V=T&~mask;System M,N;assert(M.impose(4095,8)&&N.impose(4095,8));
  bool ok=true;
  for(int a=U._Find_first();a<256;a=U._Find_next(a))if(!M.impose(X[a],4)){ok=false;break;}
  if(!ok)continue;
  for(int a=V._Find_first();a<256;a=V._Find_next(a))if(!N.impose(X[a],4)){ok=false;break;}
  if(!ok)continue;
  nranktest++;
  if(M.rank<6||N.rank<6){passed=s+1;break;} // safe rank-small relaxed fallback, never an exclusion.
  int who=(M.rank<N.rank);solcalls++;
  if(who){N.exactvalues(s^J,V,Cfits[1]);if(Cfits[1].empty())continue;M.exactvalues(s,U,Cfits[0]);}
  else{M.exactvalues(s,U,Cfits[0]);if(Cfits[0].empty())continue;N.exactvalues(s^J,V,Cfits[1]);}
  int ia=(s&~J)^J;
  for(auto [t,w]:Cfits[0]){if(passed)break;for(auto [u,v]:Cfits[1]){
   int K=t^u^ia,kap=hp[pc(K&P)][pc(K&~P)];
   if(kap<0)continue;int low=BAD;
   for(int S:LT)low=std::max(low,lo4[S]+lc[0][K^h^S^J]);
   if(w+v+kap+low+wg>=Demand){passed=s+1;break;}
  }}
  if(passed)break;
 }
 if(Cache.size()>300000)Cache.clear();
 Cache[k]=passed;
 if(passed)npass++;
 return passed>0;
}
std::pair<int,int> ranges(const int*a,const int*b){
 int e=a[0]+a[2],ea=a[0],eb=b[0];if(e!=b[0]+b[2])return {-1,-1};int o=a[1]+a[3],oa=a[1],ob=b[1];if(o!=b[1]+b[3])return {-1,-1};
 int emin=abs(ea-eb),emax=std::min(ea+eb,2*e-ea-eb);
 int omin=o-std::min(oa+ob,2*o-oa-ob),omax=o-abs(oa-ob);
 return {emin+omin,emax+omax};
}
void init(const char*bank){
 std::string O=bank;std::ifstream f(O+"/h6");
 int w,d;
 while(f>>w>>d){assert(d==4);A12 a;for(int&v:a){f>>v;assert(-MAX<=v&&v<=MAX);}assert(Temp.emplace(a,w).second);}
 assert(Temp.size()==13068);
 bool val[61]={};for(auto&[a,wt]:Temp)for(int v:a)val[v+30]=true;
 for(int v=-30;v<=30;v++)if(val[v+30])possible[(v+400)&3].push_back(v);
 std::map<Buck,int> V;
 f.close();f.open(O+"/h4");int nh=0;
 while(f>>w>>d){assert(d==4);Buck a{};for(int i=0;i<12;i++){int v;f>>v;int r=(v+1024)&7;int p=r&1;a[p*4+(r>>1)]++;}auto&ww=V[a];ww=std::max(ww,w);nh++;}
 assert(nh==16299);
 for(auto &a:hp)for(int&x:a)x=BAD;
 for(auto&[a,w]:V)for(auto&[b,v]:V){
  auto [e1,e2]=ranges(a.data(),b.data());if(e1<0)continue;
  auto [o1,o2]=ranges(a.data()+4,b.data()+4);if(o1<0)continue;
  for(int a=o1;a<=o2;a+=2)for(int b=e1;b<=e2;b+=2)hp[a][b]=std::max(hp[a][b],w+v);
 }
 for(auto &a:low0)for(int&x:a)x=BAD;
 f.close();f.open(O+"/lo");int nl=0;
 while(f>>w>>d){assert(d==2);int odd=0,ins=0,outs=0;for(int i=0;i<12;i++){int v;f>>v;int r=(v+1024)&3;odd+=r&1;ins+=r==3;outs+=r==2;}
  if(odd==4)low0[ins][outs]=std::max(low0[ins][outs],w);nl++;}
 assert(nl==162);
 int a=0;for(int r:{P,C,C^Q}){for(int z=0;z<4096;z++)lc[a][z]=low0[pc(z&r)][pc(z&~r)];a++;}
 for(int t=0;t<8;t++)LT[t]=((t&1)?P:0)^((t&2)?Q:0)^((t&4)?C:0);
 int w1[8],w2[8];for(int t=0;t<8;t++){w1[t]=w2[t]=BAD;for(int x=0;x<4096;x++){int y=x^LT[t];w1[t]=std::max(w1[t],lc[1][x]+lc[1][y]);w2[t]=std::max(w2[t],lc[2][x]+lc[2][y]);}}
 std::fill(lo4,lo4+4096,BAD);for(int i=0;i<8;i++)for(int j=0;j<8;j++)if(((i^j)>>1&1)==(1^(j>>2&1)))lo4[LT[i^j]]=std::max(lo4[LT[i^j]],w1[i]+w2[j]);
 for(int x=1;x<2048;x++)if((pc(x&P)&1)&&!(pc(x&Q)&1)&&(pc(x&C)&1))X.push_back(x);
 assert(X.size()==256);
 for(int s=0;s<4096;s++)if((pc(s)&1)&&s<(s^J)){Mask U;
  for(int j=0;j<256;j++){int x=X[j];if(((pc(x&Q)+2*pc(x&s))&3)==0)U.set(j);}
  Pairs.emplace_back(s,U);
 }
 assert(Pairs.size()==1024);
}
}
#endif
