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
const int P=15,Q=63,J=48;
int B[12],partn,ED,na,di,nf;
vector<int>E,raw;int bmask[32],e0[12];vector<int> bs,a;
struct Shape{bool rare;array<int,32>v;bool operator<(const Shape&o)const{return tie(rare,v)<tie(o.rare,o.v);}};
vector<Shape> opt[4];
vector<Shape> all;
int grp[2],grp_end[2];
bool odd(int x){return pc(x)&1;}
int encode(int v){for(int i=0;i<1<<ED;i++)if(bmask[i]==v)return i;return -1;}
bool add(int y){int z=y;for(int k=11;k>=0;k--)if((z>>k)&1){ if(e0[k])z^=e0[k];else{e0[k]=z;bs.push_back(y);return true;} }return false;}
void setup(const vector<int>&g,const vector<int>&h){
 na=g.size()+h.size();di=ED-na;nf=7-na;assert(di>=1&&na>=2&&na<=4);
 fill(e0,e0+12,0);bs.clear();add(P);add(Q);a=g;a.insert(a.end(),h.begin(),h.end());
 for(int i=0;i<(int)g.size()-1;i++)if(!add(g[i]))return;
 for(int i=0;i<(int)h.size()-1;i++)if(!add(h[i]))return;
 for(int v:E)add(v); assert(bs.size()==(unsigned)ED);
 for(int i=0;i<1<<ED;i++){int v=0;for(int j=0;j<ED;j++)if(i>>j&1)v^=bs[j];bmask[i]=v;}
 grp[0]=reduce(g.begin(),g.end(),0,bit_xor<int>());grp[1]=reduce(h.begin(),h.end(),0,bit_xor<int>());
 grp_end[0]=g.size();grp_end[1]=na;
 for(int i=0;i<na;i++){opt[i].clear();int r=a[i];set<Shape> S;auto tryAdd=[&](int pos,int neg,int v,bool rare){
  int active=0;for(int j=0;j<partn;j++)active+=bool(B[j]&(pos|neg));if(active>3)return;
  Shape q{};q.rare=rare;
  // A physical cut chosen with the exact E-syndrome, modulo a common block flip.
  for(int z=0;z<(1<<ED);z++){int x=0;
   for(int j=0;j<partn;j++){int l=B[j]&-B[j];for(int u=B[j]^l;u;u&=u-1){int e=encode(l|(u&-u));assert(e>0);if(odd(e&z))x|=u&-u;}}
   int s[3]={},ns=0;for(int j=0;j<partn;j++){int b=B[j];int w=pc(pos&b)-v*pc(neg&b)-2*(pc(pos&b&x)-v*pc(neg&b&x));if(w)s[ns++]=abs(w);}
   if(ns==0)q.v[z]=12;
   else if(ns==2&&s[0]==s[1])q.v[z]=6;
   else if(ns==3){sort(s,s+3);if(s[0]+s[1]==s[2])q.v[z]=3;}
  }
  if(find(q.v.begin(),q.v.end(),12)!=q.v.end())S.insert(q);
 };
 if(pc(r)==4){for(int i=1;i<4096;i*=2){if(r&i)tryAdd(r^i,i,1,false);else tryAdd(r,i,2,true);}}
 else for(int z=r;z;z=(z-1)&r)if(pc(z)==2)tryAdd(r^z,z,1,true);
 opt[i].assign(S.begin(),S.end());
 }
 all.clear();set<Shape>unique;
 auto go=[&](auto&&go,int i,Shape q)->void{
  if(i==na){unique.insert(q);return;}
  for(Shape t:opt[i]){if(t.rare&&q.rare)continue;for(int z=0;z<(1<<ED);z++)t.v[z]+=q.v[z];t.rare|=q.rare;go(go,i+1,t);}
 };
 go(go,0,{});all.assign(unique.begin(),unique.end());
}
int tail[6],F[32];long long charts;long long passed;int bestOff,bestT,Zset,FF;
bool fits(int go,int H){
 int lookup[32];for(int z=0;z<(1<<na);z++){int v=0;for(int k=0;k<di;k++)if(odd(z&(H>>(k*na))))v|=1<<k;lookup[z]=v;}
 int req[2][32]={};
 for(int z=1;z<(1<<na);z+=2){
  int q=(z>>1)&1,t=(z>>2),k=0,pc_act=0,previous=0;
  for(int j=0;j<2;j++){
   int top=grp_end[j]-previous-1;int o=t&((1<<top)-1);t>>=top;k+=top;
   int v=1;if(grp[j]==Q)v=q;pc_act+=pc(o)+(v^odd(o));previous=grp_end[j];
  }
  int dm=q?2:1;
  if(!pc_act&&dm>0&&q)return false;
  for(int f=0;f<(1<<nf);f++){
   int code=z|((lookup[z]^F[f])<<na);int g=pc(f&go),h=pc(f)-g;
   int v=12*dm-12*g-9*h;
   req[1][code]=max(req[1][code],v);
   req[0][code]=max(req[0][code],v-(h>0));
  }
 }
 for(const auto &s:all){
  bool yes=true;for(int i=0;i<(1<<ED);i++)if(s.v[i]<req[s.rare][i]){yes=false;break;}
  if(yes)return true;
 }
 return false;
}
void tails(int n,int a0){
 if(n==nf){
  int rankspan=1;
  for(int i=0;i<nf;i++){int s=rankspan;for(int z=0;z<(1<<di);z++)if(s>>z&1)rankspan|=1<<(z^tail[i]);}
  if(rankspan!=(1<<(1<<di))-1)return;
  int g=0;for(int z=0;z<(1<<di);z++){int k=0;for(int i=0;i<nf;i++)if(odd(z&tail[i]))k|=1<<i;if(pc(k)==1)g|=k;}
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
 if(g.size()+h.size()>4)return;
 if(any_of(g.begin(),g.end(),[&](int x){return find(h.begin(),h.end(),x)!=h.end();}))return;
 all.clear();setup(g,h);if(all.empty())return;
 charts=passed=0;bestOff=bestT=Zset=FF=0;tails(0,0);
 printf("group %zu/%zu",g.size(),h.size());for(int x:g)printf(" %03x",x);printf(" /");for(int x:h)printf(" %03x",x);
 printf(" %zu %lld %lld %d %d %d %d\n",all.size(),charts,passed,bestOff,bestT,Zset,FF);fflush(stdout);
}
int main(int ac,char**av){assert(ac==2);ifstream in(av[1]);int id,mu;ED=5;
 for(int t=0;in>>id>>mu;t++){
  partn=12-ED;for(int j=0;j<partn;j++)in>>B[j];printf("BLOCK %d %d",id,mu);for(int j=0;j<partn;j++)printf(" %03x",B[j]);puts("");fflush(stdout);
  E.clear();raw.clear();for(int r=0;r<4096;r++)if(all_of(B,B+partn,[&](int b){return !odd(b&r);})){
   E.push_back(r);if(pc(r)==4||pc(r)==6)raw.push_back(r);
  }assert(E.size()==32);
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
