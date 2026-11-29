#include "local_forest_star43.hpp"
#include <random>
#include <iostream>
#include <numeric>
#include <vector>
#include <cstdlib>
using namespace localforest43;
// Independent test: actual positive bipartite graph DSU, group signs, true known-cell union widths, arbitrary row subsets/full column degrees and arbitrary correlated-bit sign families.
bool check(const Plane&p,U m,const Plan&s,bool rowonly=false){
 int D=s.del<0?0:1<<s.del;int saved=0,red=0;
 for(int zz=s.z;zz;zz&=zz-1){int i=bit(zz);int cells=p.E[i]&~D;for(int ee=cells;ee;ee&=ee-1){auto a=p.a[i][bit(ee)];if(a.par^((a.var>=0)&&((m>>a.var)&1)))return false;}saved+=cnt(cells);red++;}
 for(int B:{s.g,s.b})if(B){if((B&s.z)||(s.b&s.g))return false;int uf[35],saw[12]{},cols=0,size=0;std::iota(uf,uf+35,0);
  auto rt=[&](int v){while(v!=uf[v])v=uf[v];return v;};
  for(int ss=B;ss;ss&=ss-1){int i=bit(ss);
   for(int ee=p.E[i]&~D;ee;ee&=ee-1){int j=bit(ee),b;auto a=p.a[i][j];b=a.par^((a.var>=0)&&((m>>a.var)&1));saw[j]|=1<<b;if(saw[j]==3)return false;
    if(b){int x=rt(i),y=rt(j+13);if(x==y)return false;uf[x]=y;}cols|=1<<j;size++;}}
  saved+=size-cnt(cols);red+=cnt(B)-1;
 }
 if(p.nfull-red<=8-(s.del>=0))return true;
 return !rowonly&&(43-(s.del<0?0:p.d[s.del])-saved<=(s.del<0?42:35));
}
bool brute(const Plane&p,U m){
 int n=p.active;for(int d=-1;d<p.q;d++){
  std::vector<int> pairs;int zs=0;for(int i=0;i<n;i++){
   Plan one{d,1<<i,0,0};if(check(p,m,one,true))return true;bool zero=true;for(int e=p.E[i]&~(d<0?0:1<<d);e;e&=e-1)if(Solver::val(p.a[i][bit(e)],m)){zero=false;break;}if(zero)zs|=1<<i;
   for(int j=0;j<i;j++){int t=(1<<i)|(1<<j);if(check(p,m,Plan{d,0,t,0},true))return true;pairs.push_back(t);
    for(int k=0;k<j;k++)if(check(p,m,Plan{d,0,t|(1<<k),0},true))return true;}
  }
  if(cnt(zs)>=2)return true;
  for(unsigned i=0;i<pairs.size();i++){
   if(zs&&(pairs[i]&zs)==0&&check(p,m,Plan{d,zs,pairs[i],0},true))return true;
   for(unsigned j=0;j<i;j++)if(!(pairs[i]&pairs[j])&&check(p,m,Plan{d,0,pairs[i],pairs[j]},true))return true;}
 }return false;
}
int main(){std::mt19937 gen(335713);long long plans=0,attempt=0,extensions=0,brutes=0,ans=0,cats[5]{};
 for(int t=0;t<12000;t++){int q=9+(t%2),n=3+gen()%7,V=2+gen()%10;Plane p;p.nfull=9;p.active=n;p.q=q;int sh[128];std::iota(sh,sh+9*q,0);std::shuffle(sh,sh+9*q,gen);
  for(int k=0;k<43;k++){int i=sh[k]/q,j=sh[k]%q;p.d[j]++;if(i>=n)continue;p.E[i]|=1<<j;p.a[i][j]={gen()%5==0?-1:(int)(gen()%V),(unsigned)(gen()%2)};}
  Solver S;S.planes={p};S.vars=V;S.limit=120;bool bad=S.reject();ans+=bad;if(bad)for(int x=0;x<(1<<V);x++){Plan z;int h=S.witness(p,x,z);assert(h&&check(p,x,z));}
  for(int a=0;a<3;a++){U m=gen()&((1<<V)-1);Plan ss;int k=S.witness(p,m,ss);if(a==0&&!k&&t<6000){assert(!brute(p,m));brutes++;}
   if(!k)continue;assert(check(p,m,ss));cats[k]++;Cut c=S.learn(p,ss,m);U free=((1u<<V)-1)&~(c.one|c.zero);if(t%7==0){for(U x=free;;x=(x-1)&free){assert(check(p,c.one|x,ss));extensions++;if(!x)break;}}else{for(int i=0;i<8;i++){assert(check(p,c.one|(free&gen()),ss));extensions++;}}plans++;}
   attempt+=S.tries;
 }
 std::cout<<"PASS unsigned 43 true-entry masks partial active row prefixes 12000 learned plans "<<plans<<" independent prime-geometric extension validations "<<extensions<<" exhaustive oracle-negative row-count comparisons "<<brutes<<" exact universal certificates checked densely "<<ans<<" iterations "<<attempt<<" reason counts";for(auto x:cats)std::cout<<" "<<x;std::cout<<"\n";
}
