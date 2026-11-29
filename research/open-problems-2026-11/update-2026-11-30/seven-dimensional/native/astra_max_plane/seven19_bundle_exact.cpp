// Independent five-fold integer search by COMPLETE bundles rather than selecting single sheets in a row-by-row order. For every unidentified source bundle, grant its best pointwise score on every original point (different maximizers allowed), then require L genuine remaining sheets to cover that optimistic deficit on actual 3-cubes. A negative prefix or leaf is a rigorous contradiction.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include "seven19_two_planes.hpp"
#include <vector>
using namespace std;using U=uint64_t;using R=array<signed char,128>;using S=array<int,7>;using F=array<int,5>;struct B{R x{};array<int,3> ids{-1,-1,-1};};struct Bundle{vector<B>b;R mx{};};
int pc(int v){return __builtin_popcount((unsigned)v);}int N,A,L,K,ng;bool useAffine=false,useCsp=false;F old;R D;vector<F> q;vector<R> X;vector<int>dual,sing[5],tri;vector<vector<int>>perms;vector<S>sec;vector<unsigned char> local;array<int,7> pw;bool triangle(int g){for(int a:tri)if((a&g)==a)return true;return false;}
array<Bundle,5> bb;array<int,5> order;long long nodes[7]{},hits=0,nmask=0;vector<int>chosen;
bool optimistic(R const&s,int n){for(int j=0;j<128;j++)if(s[j]<0)return false;for(int i=0;i<n;i++){int v=0;S const&t=sec[i];for(int j=0;j<7;j++)v+=pw[j]*max(0,L-(int)s[t[j]]);if(!local[v]){if(i)swap(sec[i],sec[i/2]);return false;}}return true;}
void dfs(const R&s,int at){
 nodes[at]++;if(useAffine && !Native2::allow(s,at<ng))return;if(!optimistic(s,at==ng?(useAffine?0:sec.size()):at<=1?40:12))return;
 if(at==ng){hits++;if(hits<=5){cerr<<"possible "<<chosen.size();for(int v:chosen)cerr<<" "<<v;cerr<<"\n";}return;}
 int e=order[at];for(B const&b:bb[e].b){R q;for(int j=0;j<128;j++)q[j]=s[j]-b.x[j];int l=chosen.size();for(int x:b.ids)if(x>=0)chosen.push_back(x);dfs(q,at+1);chosen.resize(l);}
}
void build(int e,int pos,int req,int g,B &now){
 if(!req){bb[e].b.push_back(now);for(int j=0;j<128;j++)bb[e].mx[j]=max(bb[e].mx[j],now.x[j]);return;}
 for(int a=pos;a<(int)sing[e].size();a++){int i=sing[e][a],b=1<<q[i][e];if((g&b)||triangle(g|b))continue;now.ids[req-1]=i;for(int t=0;t<128;t++)now.x[t]+=X[i][t];build(e,a+1,req-1,g|b,now);for(int t=0;t<128;t++)now.x[t]-=X[i][t];now.ids[req-1]=-1;}
}
#include "seven19_bundle_csp.hpp"
void mask(int m){F d{},g=old;chosen.clear();R s{};for(int j=0;j<127;j++)s[j]=L-D[j];
 for(int b=m;b;b&=b-1){int i=dual[__builtin_ctz(b)];chosen.push_back(i);for(int e=0;e<5;e++)if(q[i][e]>=0){int x=1<<q[i][e];if(g[e]&x)return;g[e]|=x;d[e]++;}for(int j=0;j<128;j++)s[j]+=X[i][j];}
 for(auto h:g)if(triangle(h))return;int k=pc(m);for(int e=0;e<5;e++)k+=max(0,3-d[e]);if(k!=K)return;for(int i:chosen){bool ok=false;for(int e=0;e<5;e++)if(q[i][e]>=0&&d[e]<=3)ok=true;if(!ok)return;}ng=0;
 for(int e=0;e<5;e++){int r=max(0,3-d[e]);if(!r)continue;order[ng++]=e;bb[e]=Bundle();B b;build(e,0,r,g[e],b);if(bb[e].b.empty())return;R mx=bb[e].mx;for(int j=0;j<128;j++)s[j]+=mx[j];for(B&b:bb[e].b)for(int j=0;j<128;j++)b.x[j]=mx[j]-b.x[j];}
 sort(order.begin(),order.begin()+ng,[](int a,int b){return bb[a].b.size()<bb[b].b.size();});nmask++;if(useCsp)CSP::start(s);else dfs(s,0);
}
int main(int ac,char**av){assert(ac>=2);string d=av[1];string flag=ac>=3?string(av[ac-1]):"";useCsp=flag=="--csp"||flag=="--csp2";useAffine=flag=="--affine2"||flag=="--csp2";int G;ifstream f(d+"/input");f>>G>>L>>N>>A;K=14-L;for(int&i:old)f>>i;for(int j=0;j<127;j++){int v;f>>v;D[j]=v;}q.resize(N);X.resize(N);for(int i=0;i<N;i++){U a,b;f>>a>>b;int n=0,jj=-1;for(int e=0;e<5;e++){f>>q[i][e];if(q[i][e]>=0)n++,jj=e;}if(n==1)sing[jj].push_back(i);else{assert(n==2);dual.push_back(i);}for(int s=1;s<128;s++)X[i][s-1]=((s<64?a:b)>>(s%64))&1;}
 vector<int>ord(N);perms.resize(A,vector<int>(dual.size()));for(auto&h:perms){for(int&j:ord)f>>j;for(int j=0;j<dual.size();j++){h[j]=find(dual.begin(),dual.end(),ord[dual[j]])-dual.begin();assert(h[j]<dual.size());}}sec.resize(1701);for(S&c:sec)for(int&z:c)f>>z;reverse(sec.begin(),sec.end());
 int id[7][7],u=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)id[i][j]=u++;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++)tri.push_back((1<<id[i][j])|(1<<id[i][k])|(1<<id[j][k]));int v=1;for(int j=0;j<7;j++)pw[j]=v,v*=L+1;local.resize(v);ifstream qf(d+"/qsub",ios::binary);qf.read((char*)local.data(),v);assert(qf);
 vector<int>masks;if((!useAffine&&!useCsp&&ac==3)||((useAffine||useCsp)&&ac==4)){ifstream h(av[2]);int m;while(h>>m)masks.push_back(m);}else for(int m=1;m<(1<<dual.size());m++){if(pc(m)>K||pc(m)<15-K)continue;bool ok=true;for(auto&p:perms){int z=0;for(int b=m;b;b&=b-1)z|=1<<p[__builtin_ctz(b)];if(z<m){ok=false;break;}}if(ok)masks.push_back(m);}
 for(int m:masks)mask(m);if(useCsp)cout<<"arc-consistent bundle CSP "<<CSP::calls<<" full propagation nodes; ";cout<<(useAffine?"native affine actual two-plane oracle ":"")<<"graph "<<G<<" K "<<K<<" exact physical complete-bundle masks "<<nmask<<"; nodes";for(int i=0;i<=5;i++)cout<<" "<<nodes[i];cout<<"; leaf selections passing all actual three-cubes "<<hits<<"\n";}
