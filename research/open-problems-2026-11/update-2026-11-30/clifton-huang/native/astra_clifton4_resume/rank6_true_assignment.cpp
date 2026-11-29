#include <vector>
#include <array>
#include <fstream>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <cstdio>
using namespace std;struct Row{array<int,9>a,raw;};const int BAD=-1000000000;int cap[7][127];
int check(const Row&r,int m,int &pairs){int best=BAD;int sx=0;for(int q:r.raw)sx^=q;
 for(int l=0;l<9;l++)if(cap[0][r.a[l]]>0 && sx==r.raw[l]){int z=63^r.raw[l];
 for(int a=0;a<9;a++)if(a!=l&&cap[5][r.a[a]]>0)
 for(int b=a+1;b<9;b++)if(b!=l&&(r.raw[a]^r.raw[b])==z&&cap[5][r.a[b]]>0)
 for(int c=0;c<9;c++)if(c!=l&&c!=a&&c!=b&&cap[6][r.a[c]]>0)
 for(int d=c+1;d<9;d++)if(d!=l&&d!=a&&d!=b&&(r.raw[c]^r.raw[d])==z&&cap[6][r.a[d]]>0){
  array<int,4> rr;int ct=0;for(int j=0;j<9;j++)if(j!=l&&j!=a&&j!=b&&j!=c&&j!=d)rr[ct++]=j;assert(ct==4);
  int base=cap[0][r.a[l]]+cap[5][r.a[a]]+cap[5][r.a[b]]+cap[6][r.a[c]]+cap[6][r.a[d]];
  do{int u=0;bool ok=true;
   if(m==2 && (r.raw[rr[0]]!=r.raw[rr[1]]||r.raw[rr[2]]!=r.raw[rr[3]]))continue;
   for(int j=0;j<4;j++){int t=m==4?j+1:(j<2?1:m==1?2:3),w=cap[t][r.a[rr[j]]];if(w<=0){ok=false;break;}u+=w;}
   if(ok){pairs++;best=max(best,base+u);}
  }while(next_permutation(rr.begin(),rr.end()));
 }}
 return best;}
int main(int ac,char**av){assert(ac==3);ifstream f(av[1]),g(av[2]);vector<Row>R;for(Row r;g>>r.a[0];){for(int j=1;j<9;j++)g>>r.a[j];for(int&x:r.raw)g>>x;R.push_back(r);}assert(R.size()>=900);
 for(int a=0;a<126*6;a++){int j;f>>j;}string h;int id,ml,all[3]={},total=0;while(f>>h>>id>>ml){assert(h=="h");total+=ml;for(auto&a:cap)for(int&w:a)f>>w;
  int c=0;for(int m:{1,2,4}){int ans=BAD,hit=0,S=0,sp=0;for(auto&r:R){int p=0,v=check(r,m,p);S+=p;v+=6*246633+232132-2810576;if(v>=0){hit++;sp+=p;}ans=max(ans,v);}
   printf("%d %d %d %d %d %d %d\n",id,ml,m,ans,hit,S,sp);if(ans<0)all[c]+=ml;c++;}
 }
 printf("TOTAL %d %d %d out of %d\n",all[0],all[1],all[2],total);assert(total==346);
}
