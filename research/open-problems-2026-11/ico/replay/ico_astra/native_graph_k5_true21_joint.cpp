// Real independent circuit marks in the 9-element 2D Gale diagram. Every
// true balanced circuit image of right rows lies in K, not just the chosen
// 21/22, enforcing simultaneous native upper supports on all of its members.
// Graph strength is necessary only; a live search leaf is not an NMF.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <string>
using namespace std;using M=uint32_t;const M all=(1u<<30)-1;int lo(M a){return __builtin_ctz(a);}int pc(M a){return __builtin_popcount(a);}int H[2],F[10],fi[24];M S[24],T[24];vector<M>K,ray[1024],models[100];vector<int>rv[1024];struct CL{M u,l;};unordered_map<M,CL>cache[1025];long long nodes,cap,clipzero,rootfail,marksfail,halldead,hit;int cid,cat,E,share,fr[10],drop[9];vector<M>C;int ne;struct Target{M allow,need;int r,c;};vector<Target>rows;
CL bound(int d,M a){auto&map=cache[d];auto it=map.find(a);if(it!=map.end())return it->second;auto&r=d==1024?K:ray[d];M u=0,l=all,t[10];for(int j=0;j<10;j++)t[j]=all;int ds=d==1024?0:d,f=0;
 for(unsigned i=0;i<r.size();i++)if(!(r[i]&~a)){M b=r[i];u|=b;l&=b;if(ds){M g=rv[d][i];f|=g;for(;g;g&=g-1)t[lo(g)]&=b;}}
 if(!u||f!=ds)return map[a]={0,0};for(M j=ds;j;j&=j-1)l|=t[lo(j)];return map[a]={u,l};}
struct State{array<M,9>u,v;array<int,22>mark;M used;};bool reduce(State&x){for(int it=0;it<80;it++){bool ch=false;
 for(int k=0;k<9;k++){auto [u,v]=bound(drop[k],x.u[k]);if(!u||(x.v[k]&~u))return false;ch|=x.u[k]!=u||bool(v&~x.v[k]);x.v[k]|=v;x.u[k]=u;}
 for(int j=0;j<int(C.size());j++){M U=0,V=0,once=0;for(M z=C[j];z;z&=z-1){int k=lo(z);once=(once&~x.u[k])|(x.u[k]&~U);U|=x.u[k];V|=x.v[k];}auto [u,lv]=bound(1024,U);if(!u||(V&~u))return false;M need=lv;
  for(int i=0;i<ne;i++)if(x.mark[i]==j)need|=rows[i].need;
  if(need&~u)return false;
  for(M z=C[j];z;z&=z-1){int k=lo(z);M v=once&x.u[k]&need;ch|=bool(x.u[k]&~u)||bool(v&~x.v[k]);x.u[k]&=u;x.v[k]|=v;}
 }
 if(!ch)return true;}assert(false);return false;}
bool augment(int r,vector<M>&poss,int *match,M&seen){for(M z=poss[r]&~seen;z;z&=z-1){int j=lo(z);if(seen>>j&1)continue;seen|=1u<<j;if(match[j]<0||augment(match[j],poss,match,seen)){match[j]=r;return true;}}return false;}
int go(State x){if(++nodes>cap)return 2;if(!reduce(x)){clipzero++;return 0;}int choice=-1;M opts=0;vector<M>poss(ne);M must[22]={};bool imp=false;
 for(int i=0;i<ne;i++){auto [a,need,r,fix]=rows[i];if(x.mark[i]>=0)continue;M good=0,src=511;array<M,9>nu{};for(int k=0;k<9;k++){if(x.v[k]&~a)continue;if(fi[r]>=0&&(drop[k]>>fi[r]&1))continue;auto b=bound(drop[k],x.u[k]&a);if(!b.u||(x.v[k]&~b.u))continue;nu[k]=b.u;}
  for(int j=0;j<int(C.size());j++){if(x.used>>j&1||(fix>=0&&fix!=j))continue;M v=0,d=C[j],lv=0;bool ok=true;for(M z=d;z;z&=z-1){int k=lo(z);if(!nu[k]){ok=false;break;}v|=nu[k];lv|=x.v[k];}
   if(!ok||(need&~v))continue;auto b=bound(1024,v);if(!b.u||((lv|need)&~b.u))continue;good|=1u<<j;src&=d;}
  if(!good){marksfail++;return 0;}poss[i]=good;must[i]=src;
  if(choice<0||pc(good)<pc(opts)){choice=i;opts=good;}
  for(M z=src;z;z&=z-1){int k=lo(z);if(x.u[k]&~a)imp=true;}
 }
 if(choice<0){hit++;return 1;}
 // Set all forced row incidences even before choosing a witness circuit.
 if(imp){for(int i=0;i<ne;i++)for(M z=must[i];z;z&=z-1)x.u[lo(z)]&=rows[i].allow;return go(x);}
 int mat[30];fill(mat,mat+30,-1);for(int i=0;i<ne;i++)if(x.mark[i]<0){M seen=0;if(!augment(i,poss,mat,seen)){halldead++;return 0;}}
 int stat=0;for(M m=opts;m;m&=m-1){int j=lo(m);State y=x;y.mark[choice]=j;y.used|=1u<<j;for(M z=C[j];z;z&=z-1)y.u[lo(z)]&=rows[choice].allow;stat=go(y);if(stat)return stat;}return 0;}
int main(int ac,char**v){assert(ac>=7);ifstream ge(v[1]),casef(v[2]);for(int&h:H)ge>>h;fill(fi,fi+24,-1);for(int i=0;i<10;i++){ge>>F[i];fi[F[i]]=i;}for(M&a:S)ge>>a;for(M&a:T)ge>>a;int t;ge>>t;K.resize(t);for(M&a:K)ge>>a;ge>>t;
 for(int i=0;i<t;i++){int d,n;ge>>d>>n;ray[d].resize(n);for(M&a:ray[d])ge>>a;sort(ray[d].begin(),ray[d].end());}ge>>t;for(int i=0;i<t;i++){int num;ge>>num;models[i].resize(num);for(M&a:models[i])ge>>a;}assert(ge);for(int d=0;d<1024;d++)for(M r:ray[d]){int a=0;for(M z=d;z;z&=z-1){int b=z&-z;auto&v=ray[d^b];assert(!v.empty());if(!binary_search(v.begin(),v.end(),r))a|=b;}rv[d].push_back(a);}
 int sh=atoi(v[3]),mo=atoi(v[4]);cap=atoll(v[5]);int min=atoi(v[6]);int max=ac>7?atoi(v[7]):2147483647;
 while(casef>>cid>>cat>>E>>share){for(int&v:fr)casef>>v;for(int&v:drop)casef>>v;if(cid%mo!=sh||cid<min||cid>max)continue;C=models[cat];rows.clear();for(int i=0;i<24;i++)if(i!=H[0]&&i!=H[1]&&!(share&&i==15))rows.push_back({(share&&i==13)?(S[i]&S[15]):S[i],T[i],i,fi[i]<0?-1:fr[fi[i]]});ne=rows.size();State x;x.mark.fill(-1);x.u.fill(all);x.v.fill(0);x.used=0;nodes=clipzero=marksfail=halldead=hit=0;int z=go(x);
 cout<<cid<<" type "<<cat<<" E "<<E<<" share "<<share<<" calls "<<nodes<<" joint0 "<<clipzero<<" marks "<<marksfail<<" hall "<<halldead<<" leaf "<<hit<<" "<<(z==0?"NONE":z==1?"OPEN":"LIMIT")<<endl;
 }}
