#include <array>
#include <vector>
#include <fstream>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <algorithm>
#include <cstdlib>
using namespace std;
using Row=array<int,9>;
using A5=array<int,5>;
struct H{int id,mu;A5 b;};
int pc(int x){return __builtin_popcount((unsigned)x);}
int main(int ac,char**av){
 assert(ac>=7&&((ac-4)%2)==0);int np=(ac-4)/2;assert(np<=8);
 vector<A5>V;ifstream v(av[1]);for(A5 a;v>>a[0]>>a[1]>>a[2]>>a[3]>>a[4];)V.push_back(a);
 int n=V.size();vector<Row>P;ifstream p(av[2]);for(Row z;p>>z[0]>>z[1]>>z[2]>>z[3]>>z[4]>>z[5]>>z[6]>>z[7]>>z[8];)P.push_back(z);
 vector<H>HH;ifstream h(av[3]);for(H x;h>>x.id>>x.mu>>x.b[0]>>x.b[1]>>x.b[2]>>x.b[3]>>x.b[4];)HH.push_back(x);
 array<ifstream,8> caps;int L[8];for(int k=0;k<np;k++){L[k]=atoi(av[4+2*k]);caps[k].open(av[5+2*k]);}
 vector<array<vector<int>,7>>cap(np);for(auto&a:cap)for(auto&b:a)b.resize(n);
 vector<int> zero(n),uone(n);
 for(int j=0;j<n;j++)for(int k=0;k<5;k++){if(!V[j][k])zero[j]|=1<<k;if(V[j][k]==2)uone[j]|=1<<k;}
 int tot=0,label[2]={};
 for(const auto &h:HH){
  tot+=h.mu;int block0=0;for(int i=0;i<5;i++)if(pc(h.b[i])==1)block0|=1<<i;
  int t=pc(block0);assert(t<=2);
  for(int k=0;k<np;k++){
   int id,mu;caps[k]>>id>>mu;assert(caps[k]&&id==h.id&&mu==h.mu);
   for(auto &a:cap[k])for(int&b:a)caps[k]>>b;
   // In a complete 11D cover, the at-least-4 singleton demands on the non-isolated labels are independent of any excess singleton hits already on the 4D quotient.
   for(int j=0;j<n;j++)for(int i=0;i<7;i++)if(cap[k][i][j]>=0)cap[k][i][j]-=L[k]*pc(uone[j]&block0);
  }
  int need[8];for(int k=0;k<np;k++)need[k]=(2810576+4*L[k]*(12-t))-(7*246633+21*L[k]+max(0,232132-246633+L[k]));
  auto solve=[&](int mode)->pair<long long,int>{
   long long sol=0;int margin=-100000000; int ix[4]={1,2,3,4};
   if(mode==0){ix[0]=ix[1]=1;ix[2]=ix[3]=2;}
   for(const Row &r:P){
    int zeros=0;for(int i=5;i<9;i++)zeros+=((zero[r[i]]&block0)==block0);
    if(zeros<2)continue;
    for(int sw=0;sw<2;sw++){
     int maxpre[8]={};bool okay=true;
     for(int k=0;k<np;k++){
      auto&a=cap[k];int hp=sw?3:1,hq=sw?1:3;
      int Q[]={a[0][r[0]],a[5][r[hp]],a[5][r[hp+1]],a[6][r[hq]],a[6][r[hq+1]]};
      for(int v:Q){if(v<0){okay=false;break;}maxpre[k]+=v;}
      if(!okay)break;
     }
     if(!okay)continue;
     array<int,4> q{r[5],r[6],r[7],r[8]};sort(q.begin(),q.end());
     do{
      bool z0=(zero[q[0]]&block0)==block0,z1=(zero[q[1]]&block0)==block0,z2=(zero[q[2]]&block0)==block0,z3=(zero[q[3]]&block0)==block0;
      if(mode==0&&!(z0&&z1)&&!(z2&&z3))continue;
      if(mode==1&&!(z0&&z3)&&!(z1&&z2))continue;
      int v=100000000;
      for(int k=0;k<np;k++){
       int y=maxpre[k]-need[k];
       for(int j=0;j<4;j++){int add=cap[k][ix[j]][q[j]];if(add<0){y=-100000000;break;}y+=add;}
       v=min(v,y);
      }
      margin=max(margin,v);
      sol+=(v>=0);
     }while(next_permutation(q.begin(),q.end()));
    }
   }
   return {sol,margin};
  };
  auto a=solve(0),b=solve(1);if(a.first)label[0]+=h.mu;if(b.first)label[1]+=h.mu;
  cout<<h.id<<" "<<h.mu<<" "<<t<<" "<<a.first<<" "<<a.second<<" "<<b.first<<" "<<b.second<<endl;
 }
 printf("TOTAL L=%d remaining1=%d remaining4=%d\n",tot,label[0],label[1]);
}
