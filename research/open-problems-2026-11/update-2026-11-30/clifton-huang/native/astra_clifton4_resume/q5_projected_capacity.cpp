#include <cassert>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <climits>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <tuple>
#include <numeric>
#include <iterator>
using namespace std;int pc(int x){return __builtin_popcount(x);}struct H{int id,m,b[6];};struct row{int w,d,a[12],o;};struct Slot{int n,o,v;bool operator<(const Slot&x)const{return tie(n,o,v)<tie(x.n,x.o,x.v);}bool operator==(const Slot&x)const{return n==x.n&&o==x.o&&v==x.v;}};using Key=array<Slot,6>;struct Qry{Key s;int took=0;int key[6];};int sk(int n,int o,int v){assert(v>=-64&&v<=64);return (n*13+o)*129+(v+64);}vector<vector<int>> lists(13*13*129);int size_[4096],pre[4096],lb[4096],ss[4096],od[4096];int cnt[6];vector<int>*ar[6];bool match(int at,int used){if(at==5)return true;for(int t:*ar[at])if(!(used&t)&&match(at+1,used|t))return true;return false;}
int main(int ac,char**av){assert(ac==5);string dir=av[1];ifstream f(av[2]);vector<H>hh;for(H h;f>>h.id>>h.m>>h.b[0]>>h.b[1]>>h.b[2]>>h.b[3]>>h.b[4]>>h.b[5];)hh.push_back(h);vector<array<int,6>>vectors;ifstream vv(av[4]);for(array<int,6> v;vv>>v[0]>>v[1]>>v[2]>>v[3]>>v[4]>>v[5];)vectors.push_back(v);int nv=vectors.size();assert(nv>0);
 vector<int>raw={15,0x82c,0x82c^15,0x82c^63,0x82c^48,15,63};vector<vector<vector<int>>> best(hh.size(),vector<vector<int>>(7,vector<int>(nv+1)));for(int mask=1;mask<4096;mask++)pre[mask]=mask&(mask-1),lb[mask]=__builtin_ctz(mask),size_[mask]=pc(mask);
 for(int ty=0;ty<7;ty++){int d=ty<5?2:4,hm=raw[ty];map<Key,int> mp;vector<Qry>qs;vector<vector<int>> ix(hh.size(),vector<int>(nv));for(int j=0;j<(int)hh.size();j++)for(int k=0;k<nv;k++){Key x;for(int b=0;b<6;b++)x[b]={pc(hh[j].b[b]),pc(hh[j].b[b]&hm),vectors[k][b]*d};sort(x.begin(),x.end());auto [it,add]=mp.emplace(x,qs.size());if(add){Qry q;q.s=x;for(int i=0;i<6;i++)q.key[i]=sk(x[i].n,x[i].o,x[i].v);qs.push_back(q);}ix[j][k]=it->second;}
 ifstream in(dir+"/"+(ty<5?"lo":ty==5?"h4":"h6"));vector<row>rr;for(row r;in>>r.w>>r.d;){r.o=0;for(int&i:r.a){in>>i;r.o+=(i&1);}if(r.o==pc(hm))rr.push_back(r);}assert(rr.size());sort(rr.begin(),rr.end(),[](auto&a,auto&b){return a.w>b.w;});vector<int>uns(qs.size());iota(uns.begin(),uns.end(),0);int iter=0;
 for(auto&r:rr){if(uns.empty())break;iter++;vector<int>active;for(int m=1;m<4096;m++){int z=lb[m];ss[m]=ss[pre[m]]+r.a[z];od[m]=od[pre[m]]+(r.a[z]&1);if(ss[m]<-64||ss[m]>64)continue;int k=sk(size_[m],od[m],ss[m]);if(lists[k].empty())active.push_back(k);lists[k].push_back(m);}vector<int>nxt;for(int i:uns){auto &q=qs[i];bool ok=true;for(int j=0;j<6;j++){auto &v=lists[q.key[j]];if(v.empty()){ok=false;break;}ar[j]=&v;}if(ok){sort(ar,ar+6,[](auto*a,auto*b){return a->size()<b->size();});ok=match(0,0);}if(ok)q.took=r.w;else nxt.push_back(i);}for(int k:active)lists[k].clear();uns.swap(nxt);}
 for(int j=0;j<(int)hh.size();j++){best[j][ty][nv]=rr.front().w;for(int k=0;k<nv;k++)best[j][ty][k]=qs[ix[j][k]].took;}
 fprintf(stderr,"row type %d input %zu query classes %zu impossible %zu visited templates %d\n",ty,rr.size(),qs.size(),uns.size(),iter);}
 ofstream out(av[3]);for(int k=0;k<nv;k++){for(int i:vectors[k])out<<i<<" ";out<<"\n";}for(int j=0;j<(int)hh.size();j++){out<<"h "<<hh[j].id<<" "<<hh[j].m<<"\n";for(int t=0;t<7;t++){for(int w:best[j][t])out<<w<<" ";out<<"\n";}}}
