#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <array>
#include <vector>
#include <bitset>
#include <cassert>
using namespace std;
int pc(int x){return __builtin_popcount((unsigned)x);}using UL=__uint128_t;using B=bitset<1024>;
struct Hit{B one,two,three;};
struct Opt{int raw;array<B,4>hit;B parity;array<int,4>score;int ub;};
int model;constexpr int P=0xf,Q=0x3f,C=0x82c;B ALL,TWO,THREE;vector<Opt>OO;vector<pair<UL,int>>test;vector<int>col2test[128],bd[7];int pick[6],signs[6],wantMass;long long nodes,leaves,parleaf,truleaf;
void parts(int left,vector<int>&x,vector<vector<int>>&ret){if(left==0){ret.push_back(x);return;}int lb=left&-left;for(int q=left;q;q=(q-1)&left)if(q&lb){x.push_back(q);parts(left^q,x,ret);x.pop_back();}}
void tests(int dep,vector<int>&x,vector<vector<int>>*fs){
 if(dep==6){int b=12-x.size();if(b<3||b>5)return;UL u=0;int kn=0;for(int j=0;j<OO.size();j++)if(all_of(x.begin(),x.end(),[&](int s){return (pc(s&OO[j].raw)%2)==0;})){u|=UL(1)<<j;kn++;}if(kn>=b)test.emplace_back(u,b-1);return;}
 for(auto&v:fs[dep]){for(int z:v)x.push_back(z);tests(dep+1,x,fs);for(int z:v)x.pop_back();}
}
bool orient(int k,Hit h,int mass){if(k==6){truleaf++;return h.one==ALL&&(h.two&TWO)==TWO&&(h.three&THREE)==THREE;}
 B must1=(ALL&~h.one)|(TWO&~h.two)|(THREE&~h.three);if(k==5&&((TWO&~h.one)|(THREE&~h.two)).any())return false;
 int vmax=0;for(int j=k+1;j<6;j++)vmax+=OO[pick[j]].ub;const Opt&o=OO[pick[k]];
 for(int t=0;t<4;t++){
  if(mass+o.score[t]+vmax<wantMass)continue;
  if(k==5&&(must1&~o.hit[t]).any())continue;
  signs[k]=t;
  if(orient(k+1,{h.one|o.hit[t],h.two|(h.one&o.hit[t]),h.three|(h.two&o.hit[t])},mass+o.score[t]))return true;
 }
 return false;
}
bool dfs(int k,int next,int mass){nodes++;if(k==6){
 leaves++;Hit v{};for(int j:pick){v.three|=v.two&OO[j].parity;v.two|=v.one&OO[j].parity;v.one|=OO[j].parity;}
 if(v.one!=ALL||(v.two&TWO)!=TWO||(v.three&THREE)!=THREE)return false;
 parleaf++;return orient(0,{},0);
 }
 int vmax=0;for(int j=next;j<OO.size();j++)vmax=max(vmax,OO[j].ub);
 if(mass+(6-k)*vmax<wantMass)return false;
 for(int j=next;j<=int(OO.size())-(6-k);j++){
  bool ok=true;for(int t:col2test[j])if(bd[k][t]>=test[t].second){ok=false;break;}
  if(!ok)continue;
  bd[k+1]=bd[k];for(int t:col2test[j])bd[k+1][t]++;
  pick[k]=j;if(dfs(k+1,j+1,mass+OO[j].ub))return true;
 }
 return false;
}
int main(int ac,char**av){
 assert(ac==3);model=atoi(av[2]);assert(model==0||model==1||model==4);ifstream f(av[1]);
 int id,mu,all=0,gone=0;array<int,6> b;
 while(f>>dec>>id>>mu>>hex>>b[0]>>b[1]>>b[2]>>b[3]>>b[4]>>b[5]){
  if(id!=19068&&id!=19072&&id!=19472&&id!=19477&&id!=19937&&id!=19939)continue;int full=0,act=0;for(int y:b){assert(y&&!(full&y)&&pc(y&P)%2==0&&pc(y&Q)%2==0&&pc(y&C)%2==0);full|=y;if(pc(y)>1)act|=y;}assert(full==4095&&pc(act)==8&&count_if(b.begin(),b.end(),[&](int z){return pc(z)==1;})==4);
  int ref=act&-act;vector<int>X;ALL.reset();TWO.reset();THREE.reset();
  for(int x=0;x<4096;x++)if((x&act)==x&&!(x&ref)){
   int p=pc(x&P)&1,q=pc(x&Q)&1,c=pc(x&C)&1;
   if((model==0&&p&&q)||(model!=0&&p)||(model==1&&q&&c)){ALL.set(X.size());TWO.set(X.size());if(p&&q)THREE.set(X.size());X.push_back(x);}
  }
  wantMass=ALL.count()+TWO.count()+THREE.count();OO.clear();
  for(int r=0;r<4096;r++)if(pc(r)==4&&all_of(b.begin(),b.end(),[&](int z){return pc(z&r)%2==0;})){
   Opt o{};o.raw=r;int t=0;
   for(int j=r;j;j&=j-1){int neg=j&-j,pos=r^neg;
     for(int ii=0;ii<X.size();ii++){int x=X[ii];if(pc(x&pos)-pc(x&neg)==1)o.hit[t].set(ii);if(pc(x&r)&1)o.parity.set(ii);}
     o.ub=max(o.ub,o.score[t]=o.hit[t].count());t++;
   }
   OO.push_back(o);
  }
  assert(OO.size()<128);test.clear();vector<vector<int>>F[6];vector<int>local;
  for(int i=0;i<6;i++)parts(b[i],local,F[i]);tests(0,local,F);
  sort(test.begin(),test.end());test.erase(unique(test.begin(),test.end()),test.end());
  for(int j=0;j<OO.size();j++){col2test[j].clear();for(int t=0;t<test.size();t++)if((test[t].first>>j)&1)col2test[j].push_back(t);}
  for(auto&v:bd)v.assign(test.size(),0);nodes=leaves=parleaf=truleaf=0;
  bool ok=dfs(0,0,0);all+=mu;if(!ok)gone+=mu;printf("%d %d %d %zu %d %lld %lld %lld %lld",id,mu,int(OO.size()),test.size(),ok,nodes,leaves,parleaf,truleaf);
  if(ok)for(int k=0;k<6;k++){int r=OO[pick[k]].raw,q=r;for(int t=0;t<signs[k];t++)q&=q-1;printf(" %03x:%03x",r,q&-q);}puts("");
 }
 assert(all==60);printf("TOTAL rejects %d of %d, model %d\n",gone,all,model);
}
