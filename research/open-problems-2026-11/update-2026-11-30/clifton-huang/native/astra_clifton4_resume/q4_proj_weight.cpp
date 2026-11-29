#include <vector>
#include <array>
#include <map>
#include <set>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <numeric>
#include <string>
using namespace std;
using A=array<int,5>;
struct H{int id,mu;A b;};
struct R{int w,d;array<int,12>a;};
using K=array<int,5>;
struct T{K k;int w=-1;};
const int S=129;
int pc(int x){return __builtin_popcount((unsigned)x);}
int sk(int n,int o,int z){assert(n>=0&&n<=12&&o>=0&&o<=n&&z>=-64&&z<=64);return (n*13+o)*S+z+64;}
vector<int> bag[13*13*S];vector<int>*query[5];
bool check(int pos,int mask){
 if(pos==4)return true; 
 for(int x:*query[pos])if(!(x&mask)&&check(pos+1,x|mask))return true;
 return false;
}
int main(int ac,char**av){
 assert(ac==8);string dir=av[1];int lambda=stoi(av[6]),cut=stoi(av[7]);vector<H>HH;
 ifstream h(av[2]);for(H x;h>>x.id>>x.mu>>x.b[0]>>x.b[1]>>x.b[2]>>x.b[3]>>x.b[4];)HH.push_back(x);
 vector<A> V;ifstream v(av[3]);for(A a;v>>a[0]>>a[1]>>a[2]>>a[3]>>a[4];)V.push_back(a);int n=V.size();
 vector<vector<char>> needed(3,vector<char>(n));
 ifstream f(av[4]);for(array<int,9>a;f>>a[0]>>a[1]>>a[2]>>a[3]>>a[4]>>a[5]>>a[6]>>a[7]>>a[8];)for(int j=0;j<9;j++)needed[j==0?0:j<=4?2:1][a[j]]=1;
 const int raw[]={15,0x82c,0x823,0x813,0x81c,15,63};
 vector<vector<vector<int>>> best(HH.size(),vector<vector<int>>(7,vector<int>(n,-1)));
 int wt[4096],b0[4096],pr[4096],sum[4096]={},od[4096]={};for(int m=1;m<4096;m++)wt[m]=pc(m),b0[m]=__builtin_ctz(m),pr[m]=m&(m-1);
 for(int ty=0;ty<7;ty++){
  if(cut&&ty!=cut-1)continue;
  int d=ty<5?2:4,hm=raw[ty];map<K,int> ix;vector<T> t;
  vector<vector<int>> refs(HH.size(),vector<int>(n,-1));
  for(int i=0;i<(int)HH.size();i++)for(int j=0;j<n;j++)if(needed[ty==0?0:ty<5?1:2][j]){
   K k;
   for(int b=0;b<5;b++)k[b]=sk(pc(HH[i].b[b]),pc(HH[i].b[b]&hm),(d/2)*V[j][b]);
   sort(k.begin(),k.end());auto [p,first]=ix.emplace(k,t.size());
   if(first)t.push_back({k,-1});refs[i][j]=p->second;
  }
  vector<R> row;ifstream rr(dir+(ty<5?"/lo":ty==5?"/h4":"/h6"));for(R x;rr>>x.w>>x.d;){
   assert(x.d==d);int o=0,u=0,a=0;for(int&y:x.a){rr>>y;o+=(y&1);u+=(y==d);a+=y;}
   assert(a==2*d);if(o==pc(hm)){x.w+=lambda*u;row.push_back(x);}
  }
  sort(row.begin(),row.end(),[](const R&a,const R&b){return a.w>b.w;});vector<int> ids(t.size());iota(ids.begin(),ids.end(),0);
  int visit=0;for(const auto&r:row){if(ids.empty())break;visit++;
   vector<int> q;q.reserve(200);
   for(int m=1;m<4096;m++){int b=b0[m],x=r.a[b];sum[m]=sum[pr[m]]+x;od[m]=od[pr[m]]+(x&1);
    int k=sk(wt[m],od[m],sum[m]);if(bag[k].empty())q.push_back(k);bag[k].push_back(m);}
   vector<int> next;next.reserve(ids.size());
   for(int j:ids){const K&k=t[j].k;bool yes=true;
    for(int l=0;l<5;l++){query[l]=&bag[k[l]];if(query[l]->empty()){yes=false;break;}}
    if(yes){sort(query,query+5,[](auto*a,auto*b){return a->size()<b->size();});yes=check(0,0);}
    if(yes)t[j].w=r.w;else next.push_back(j);
   }
   for(int j:q)bag[j].clear();
   ids.swap(next);
  }
  for(int i=0;i<(int)HH.size();i++)for(int j=0;j<n;j++)if(refs[i][j]>=0)best[i][ty][j]=t[refs[i][j]].w;
  fprintf(stderr,"lambda%d type%d input %zu query %zu impossible %zu visited %d\n",lambda,ty,row.size(),t.size(),ids.size(),visit);
 }
 ofstream o(av[5]);for(int i=0;i<(int)HH.size();i++){
  o<<HH[i].id<<" "<<HH[i].mu<<"\n";
  for(const auto &b:best[i]){for(int x:b)o<<x<<" ";o<<"\n";}
 }
}
