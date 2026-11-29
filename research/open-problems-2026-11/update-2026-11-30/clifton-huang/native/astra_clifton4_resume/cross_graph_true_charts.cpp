#include <algorithm>
#include <numeric>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
#include <iostream>
using namespace std;
int pc(int x){return __builtin_popcount((unsigned)x);}
const int P=15;int Q=23,J=24;
int B[12],partn,ED,na,di,nf;
vector<int>E,raw;int bmask[32],e0[12];vector<int> bs,a;
struct Shape{bool rare;array<int,32>v;bool operator<(const Shape&o)const{return tie(rare,v)<tie(o.rare,o.v);}};
vector<Shape> opt[4], shapecache[4096];bool isdone[4096];int xcode[32];
vector<Shape> all;
int grp[2],grp_end[2];
bool odd(int x){return pc(x)&1;}
int encode(int v){for(int i=0;i<1<<ED;i++)if(bmask[i]==v)return i;return -1;}
bool add(int y){int z=y;for(int k=11;k>=0;k--)if((z>>k)&1){ if(e0[k])z^=e0[k];else{e0[k]=z;bs.push_back(y);return true;} }return false;}
const vector<Shape>& shapes_for(int r){
 if(isdone[r])return shapecache[r];isdone[r]=true;
 auto &ret=shapecache[r];ret.clear();
 if(pc(r)!=4&&pc(r)!=6)return ret;set<Shape>S;
 auto shape=[&](int u,int v,int k,bool rare){
  Shape q{};q.rare=rare;
  for(int z=0;z<(1<<ED);z++){int x=xcode[z],w[3]={},n=0;
   for(int j=0;j<partn;j++){int b=B[j];int d=pc(u&b)-k*pc(v&b)-2*(pc(u&b&x)-k*pc(v&b&x));if(d){assert(n<3);w[n++]=abs(d);}}
   if(!n)q.v[z]=12;else if(n==2&&w[0]==w[1])q.v[z]=6;
   else if(n==3){sort(w,w+3);if(w[0]+w[1]==w[2])q.v[z]=3;}
  }
  S.insert(q);
 };
 if(pc(r)==4){for(int v=1;v<4096;v*=2)if(v&r)shape(r^v,v,1,false);else shape(r,v,2,true);}
 else for(int v=r;v;v=(v-1)&r)if(pc(v)==2)shape(r^v,v,1,true);
 ret.assign(S.begin(),S.end());return ret;
}
bool can_bind(int*R,int k){
 int row[12]={},n=0;
 for(int i=0;i<12;i++){int u=0;for(int j=0;j<k;j++)u|=(R[j]>>i&1)<<j;if(u)row[n++]=u;}
 if(n>2*k)return false;
 int z[4096]={};for(int i=1;i<(1<<n);i++)z[i]=z[i&(i-1)]^row[__builtin_ctz(i)];
 int mem[4096];fill_n(mem,(1<<n),-99);mem[0]=0;
 auto go=[&](auto&&go,int m)->int{
  if(mem[m]!=-99)return mem[m];int b=m&-m;int best=-50;
  for(int t=m;t;t=(t-1)&m)if((t&b)&&!z[t])best=max(best,1+go(go,m^t));
  return mem[m]=best;
 };
 return go(go,(1<<n)-1)>=n-k;
}
void setup(const vector<int>&g,const vector<int>&h){
 na=g.size()+h.size();di=ED-na;nf=7-na;assert(di>=1&&na>=2&&na<=4);
 fill(e0,e0+12,0);bs.clear();add(P);add(Q);a=g;a.insert(a.end(),h.begin(),h.end());
 for(int i=0;i<(int)g.size()-1;i++)if(!add(g[i]))return;
 for(int i=0;i<(int)h.size()-1;i++)if(!add(h[i]))return;
 for(int v:E)add(v); assert(bs.size()==(unsigned)ED);
 for(int i=0;i<1<<ED;i++){int v=0;for(int j=0;j<ED;j++)if(i>>j&1)v^=bs[j];bmask[i]=v;}
 grp[0]=reduce(g.begin(),g.end(),0,bit_xor<int>());grp[1]=reduce(h.begin(),h.end(),0,bit_xor<int>());
 grp_end[0]=g.size();grp_end[1]=na;
 fill_n(isdone,4096,false);
 for(int z=0;z<(1<<ED);z++){int x=0;
  for(int j=0;j<partn;j++){int l=B[j]&-B[j];for(int u=B[j]^l;u;u&=u-1){int e=encode(l|(u&-u));assert(e>0);if(odd(e&z))x|=u&-u;}}
  xcode[z]=x;
 }
 for(int i=0;i<na;i++){opt[i].clear();for(const Shape&v:shapes_for(a[i]))if(find(v.v.begin(),v.v.end(),12)!=v.v.end())opt[i].push_back(v);}
 all.clear();set<Shape>unique;
 auto go=[&](auto&&go,int i,Shape q)->void{
  if(i==na){unique.insert(q);return;}
  for(Shape t:opt[i]){if(t.rare&&q.rare)continue;for(int z=0;z<(1<<ED);z++)t.v[z]+=q.v[z];t.rare|=q.rare;go(go,i+1,t);}
 };
 go(go,0,{});all.assign(unique.begin(),unique.end());
}
int tail[6],F[32];long long charts;long long passed;int bestOff,bestT,Zset,FF;
int glin[6];set<vector<int>> survive_raws;
bool fits(int go,int H){
 int lookup[32];for(int z=0;z<(1<<na);z++){int v=0;for(int k=0;k<di;k++)if(odd(z&(H>>(k*na))))v|=1<<k;lookup[z]=v;}
 int ng=0,pR[4];
 for(int i=0;i<na;i++)pR[i]=a[i];
 for(int g=go;g;g&=g-1){int i=__builtin_ctz(g),u=glin[i],v=0;assert(u);
  for(int k=0;k<di;k++)if(u>>k&1)v^=(H>>(k*na))&((1<<na)-1);
  int r=bmask[v|(u<<na)];
  if(pc(r)!=4&&pc(r)!=6)return false;
  pR[na+ng++]=r;
 }
 int tau=na+ng;
 // At most four graphic rows. Any physical cost-d partition killing d rows is fatal for d<=5.
 if(tau>=3)for(int a1=0;a1<tau;a1++)for(int b1=a1+1;b1<tau;b1++)for(int c1=b1+1;c1<tau;c1++){
  int q[]={pR[a1],pR[b1],pR[c1]};if(can_bind(q,3))return false;
 }
 if(tau==4&&can_bind(pR,4))return false;
 int req[2][32]={};
 for(int z=1;z<(1<<na);z+=2){
  int q=(z>>1)&1,t=(z>>2),pc_act=0,previous=0;
  for(int j=0;j<2;j++){
   int top=grp_end[j]-previous-1;int o=t&((1<<top)-1);t>>=top;
   int v=1;if(grp[j]==Q)v=q;pc_act+=pc(o)+(v^odd(o));previous=grp_end[j];
  }
  int dm=q?2:1;
  if(!pc_act&&dm>0&&q)return false;
  for(int f=0;f<(1<<nf);f++){
   int code=z|((lookup[z]^F[f])<<na);int h=pc(f&~go);
   int v=12*dm-9*h;
   req[1][code]=max(req[1][code],v);req[0][code]=max(req[0][code],v-(h>0));
  }
 }
 vector<Shape> ready;
 if(ng==0){Shape v{};ready.push_back(v);}
 if(ng==1)ready=shapes_for(pR[na]);
 if(ng==2){const auto&L=shapes_for(pR[na]);const auto&U=shapes_for(pR[na+1]);set<Shape> V;
  for(const auto&l:L)for(auto u:U){if(l.rare&&u.rare)continue;
   for(int i=0;i<(1<<ED);i++)u.v[i]+=l.v[i];u.rare|=l.rare;V.insert(u);
  }ready.assign(V.begin(),V.end());
 }
 for(const auto&s:all)for(const auto&t:ready){
  if(s.rare&&t.rare)continue;const auto&r=req[s.rare||t.rare];
  bool yes=true;for(int i=0;i<(1<<ED);i++)if(s.v[i]+t.v[i]<r[i]){yes=false;break;}
  if(yes){vector<int> r(pR,pR+tau);sort(r.begin()+na,r.end());survive_raws.insert(r);return true;}
 }
 return false;
}
void tails(int n,int a0){
 if(n==nf){
  int rankspan=1;
  for(int i=0;i<nf;i++){int s=rankspan;for(int z=0;z<(1<<di);z++)if(s>>z&1)rankspan|=1<<(z^tail[i]);}
  if(rankspan!=(1<<(1<<di))-1)return;
  fill_n(glin,6,0);int g=0;for(int z=0;z<(1<<di);z++){int k=0;for(int i=0;i<nf;i++)if(odd(z&tail[i]))k|=1<<i;if(pc(k)==1){g|=k;glin[__builtin_ctz(k)]=z;}}
  if(na+pc(g)>ED-1)return;
  F[0]=0;for(int b=1;b<(1<<nf);b++)F[b]=F[b&(b-1)]^tail[__builtin_ctz(b)];
  int v=0;for(int i=0;i<nf;i++)v|=tail[i]<<(i*di);
  for(int H=0;H<(1<<(na*di));H++){
   charts++;
   if(fits(g,H)){passed++;bestOff=H;bestT=v;FF|=1<<pc(g);if(na==4)Zset|=1<<v;}
  }
  return;
 }
 for(int i=a0;i<(1<<di);i++){tail[n]=i;tails(n+1,i);}
}
void run(const vector<int>&g,const vector<int>&h){
 if(g.size()+h.size()>(unsigned)(ED-1))return;
 if(any_of(g.begin(),g.end(),[&](int x){return find(h.begin(),h.end(),x)!=h.end();}))return;
 all.clear();setup(g,h);if(all.empty())return;
 charts=passed=0;bestOff=bestT=Zset=FF=0;survive_raws.clear();tails(0,0);
 printf("group %zu/%zu",g.size(),h.size());for(int x:g)printf(" %03x",x);printf(" /");for(int x:h)printf(" %03x",x);
 printf(" %zu %lld %lld %d %d %d %d\n",all.size(),charts,passed,bestOff,bestT,Zset,FF);for(const auto&r:survive_raws){printf("KEEP %zu",r.size());for(int x:r)printf(" %03x",x);printf(" / %zu %zu\n",g.size(),h.size());}fflush(stdout);
}
int main(int ac,char**av){assert(ac==3);ifstream in(av[1]);int id,mu;ED=atoi(av[2]);assert(3<=ED&&ED<=5);
 for(int t=0;in>>id>>mu;t++){
  partn=12-ED;for(int j=0;j<partn;j++)in>>B[j];printf("BLOCK %d %d",id,mu);for(int j=0;j<partn;j++)printf(" %03x",B[j]);puts("");fflush(stdout);
  E.clear();raw.clear();for(int r=0;r<4096;r++)if(all_of(B,B+partn,[&](int b){return !odd(b&r);})){
   E.push_back(r);if(pc(r)==4||pc(r)==6)raw.push_back(r);
  }assert(E.size()==(1U<<ED));
  vector<vector<int>> p,q;
  auto addGrp=[&](vector<int> x,int r){if(r==P)p.push_back(x);else if(r==Q)q.push_back(x);};
  for(int i=0;i<(int)raw.size();i++){
   addGrp({raw[i]},raw[i]);for(int j=i+1;j<(int)raw.size();j++){
    addGrp({raw[i],raw[j]},raw[i]^raw[j]);for(int k=j+1;k<(int)raw.size();k++)addGrp({raw[i],raw[j],raw[k]},raw[i]^raw[j]^raw[k]);
   }
  }
  for(int i=0;i<(int)p.size();i++){for(int j=i+1;j<(int)p.size();j++)run(p[i],p[j]);for(auto&x:q)run(p[i],x);}
 }
}
