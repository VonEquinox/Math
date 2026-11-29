#include <array>
#include <vector>
#include <fstream>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <algorithm>
#include <cstdlib>
using namespace std;
struct Pr{int ty,g;array<int,9> id,a;};vector<Pr> S[64];
int main(int argc,char**argv){assert(argc==5);ifstream cap(argv[1]),profile(argv[2]),flags(argv[3]),V(argv[4]);
 int nv=0;for(array<int,6>a;V>>a[0]>>a[1]>>a[2]>>a[3]>>a[4]>>a[5];)nv++;
 for(int i=0;i<nv;i++)for(int j=0,x;j<6;j++){cap>>x;assert(cap);}
 for(Pr p;profile>>p.g>>p.ty;){for(int&i:p.id)profile>>i;for(int&i:p.a)profile>>i;S[p.g].push_back(p);}
 int id,mu,g,t;char sep;
 array<vector<int>,7>B;for(auto &v:B)v.resize(nv+1);
 long long ass=0;int labelled[2]={},total=0;int ha=0;
 while(flags>>id>>mu>>g){
  int i,m;cap>>sep>>i>>m;assert(sep=='h'&&i==id&&m==mu);
  for(auto&v:B)for(auto&b:v)cap>>b;
  total+=mu;
  int best[2]={-100000000,-100000000};long long calc[2]={};int through=0;
  for(auto &p:S[g]){
   int xp=0;for(int x:p.a)xp^=x;
   for(int a=0;a<9;a++){
    if(xp!=p.a[a]||B[0][p.id[a]]<=0)continue;
    vector<int>pa;for(int x=0;x<9;x++)for(int y=x+1;y<9;y++)
    if(x!=a&&y!=a&&(p.a[x]^p.a[y])==(g^p.a[a]))pa.push_back((1<<x)|(1<<y));
    for(int u:pa)for(int v:pa){
     if(u&v)continue;
     int l=(511^u^v^(1<<a));array<int,4>L;int nl=0;
     for(int j=l;j;j&=j-1)L[nl++]=p.id[__builtin_ctz(j)];assert(nl==4);
     int m=7*246633-(p.ty?246633-232132:0)+B[0][p.id[a]];
     bool good=true;
     for(int j=u;j;j&=j-1){int x=B[5][p.id[__builtin_ctz(j)]];if(x<=0){good=false;break;}m+=x;}
     if(!good)continue;
     for(int j=v;j;j&=j-1){int x=B[6][p.id[__builtin_ctz(j)]];if(x<=0){good=false;break;}m+=x;}
     if(!good)continue;
     ass++;through++;if(m+4*145086<2810576&&m+4*145086-2810576<=min(best[0],best[1]))continue;
     for(int p0=0;p0<4;p0++)for(int q=p0+1;q<4;q++){
      int z=m;bool pass=true;
      for(int k=0;k<4;k++){int x=B[(k==p0||k==q)?1:2][L[k]];if(x<=0){pass=false;break;}z+=x;}
      if(pass){best[0]=max(best[0],z-2810576);calc[0]+=z>=2810576;}
     }
     sort(L.begin(),L.end());do{
      int z=m;bool pass=true;for(int k=0;k<4;k++){int x=B[1+k][L[k]];if(x<=0){pass=false;break;}z+=x;}
      if(pass){best[1]=max(best[1],z-2810576);calc[1]+=z>=2810576;}
     }while(next_permutation(L.begin(),L.end()));
    }
   }
  }
  for(int i=0;i<2;i++)if(best[i]>=0)labelled[i]+=mu;
  printf("%d %d %d %d %d %d %lld %lld\n",id,mu,g,through,best[0],best[1],calc[0],calc[1]);fflush(stdout);
 }
 assert(cap);printf("TOTAL L=%d M1=%d M4=%d visits=%lld\n",total,labelled[0],labelled[1],ass);
}
