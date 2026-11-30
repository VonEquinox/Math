#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
int pc(int x){return __builtin_popcount((unsigned)x);}int fst(int x){return __builtin_ctz((unsigned)x);}
int m,L,Q,al[8],dir[8],op[8],num[8];int z,ax,d0,d1;
vector<int> cf;
vector<pair<int,int>> newext;
map<pair<int,int>,long long>hist;
int maxn[4][4]{};
long long positiveCharts=0,relaxedPatterns=0;
int det(int i,int j){return (al[j]>al[i]?1:al[j]<al[i]?-1:0)*dir[i]*dir[j];}
bool sign3(int a,int b,int c){return (a>0&&b>0&&c>0)||(a<0&&b<0&&c<0);}
void makecir(){
 cf.clear();newext.clear();
 for(int i=0;i<Q;i++)for(int j=i+1;j<Q;j++){
  if(al[i]==al[j]&&dir[i]!=dir[j])cf.push_back((1<<i)|(1<<j));
  for(int k=j+1;k<Q;k++)if(sign3(det(j,k),-det(i,k),det(i,j)))cf.push_back((1<<i)|(1<<j)|(1<<k));
 }
 for(int I=0;I<(1<<Q);I++)if(pc(I)==3||pc(I)==4){
  int r=1;for(int U=I;U;U&=U-1)if(al[fst(U)]!=al[fst(I)])r=2;
  if(pc(I)!=r+2)continue;
  int a=-1,b=-1,n=0;for(int k=0;k<int(cf.size());k++)if((I&cf[k])==cf[k]){
   if(n==0)a=k;if(n==1)b=k;n++;
  }
  if(n==2&&(cf[a]|cf[b])==I)newext.emplace_back(a,b);
 }
}
void eval(const vector<int>&s){
 int rr[8];fill(rr,rr+L,ax*(m-ax));
 int n=ax*(m-ax);
 for(int j=0;j<int(cf.size());j++){
  int I=cf[j],k=s[j]==0?1:s[j]>0?m-ax:ax;
  n+=k;int a=al[fst(I)];
  if(pc(I)==2&&al[fst(I^(1<<fst(I)))]==a)rr[a]+=k;
 }
 for(auto[i,j]:newext)if(s[i]*s[j]==-1){
  n++;
  int I=cf[i]|cf[j];int a=al[fst(I)];
  bool one=true;for(int h=I;h;h&=h-1)if(al[fst(h)]!=a)one=false;
  if(one)rr[a]++;
 }
 if(rr[d0]<3||rr[d1]<3)return;
 int small=ax*(m-ax);for(int i=0;i<L;i++)if(i!=d0&&i!=d1)small=max(small,rr[i]);
 if(small<1)return;
 maxn[m][ax]=max(maxn[m][ax],n);hist[{m,n}]++;if(n>=19)positiveCharts++;
}
void assignH(vector<int>&s,const vector<int>&v,int j){
 if(j==(int)v.size()){eval(s);return;}
 for(int i=-1;i<=1;i++){s[v[j]]=i;assignH(s,v,j+1);}
}
void orientations(int k,int offset){
 if(k<L){
  for(int p=(k==d0||k==d1);p<=num[k]-(k==d0||k==d1);p++){
   for(int j=0;j<num[k];j++){al[offset+j]=k;dir[offset+j]=(j<p?1:-1);}
   orientations(k+1,offset+num[k]);
  }
  return;
 }
 assert(offset==Q);makecir();
 for(z=0;z<(1<<Q);z++)if(pc(z)==5){
  int transverse=0;for(int I:cf)transverse+=(I&z)==I;
  if(transverse<3)continue;
  int ext=(1<<Q)-1-z;
  for(int p=ext;;p=(p-1)&ext){
   int pp=ext^p;
   if(min(ax+pc(p),m-ax+pc(pp))>=2){
    vector<int> s,v;
    for(int I:cf){
     bool plus=I&p,minus=I&pp;
     if(plus&&minus){v.push_back(s.size());s.push_back(0);}
     else s.push_back(plus-minus);
    }
    relaxedPatterns++;assignH(s,v,0);
   }
   if(!p)break;
  }
 }
}
void partitions(int a,vector<int>&row){
 if(!a){
  for(d1=1;d1<=int(row.size()+1);d1++){
   L=row.size()+2;d0=0;int j=0;
   for(int i=0;i<L;i++)num[i]=i==d0||i==d1?5-m:row[j++];
   orientations(0,0);
  }
  return;
 }
 for(int i=1;i<=min(a,5-m);i++){row.push_back(i);partitions(a-i,row);row.pop_back();}
}
int main(){
 for(m=2;m<=3;m++){Q=10-m;for(ax=0;ax<=m;ax++){
  vector<int>v;partitions(Q-2*(5-m),v);
  cerr<<"axis slots "<<m<<" positive "<<ax<<" max relaxed N "<<maxn[m][ax]<<" cumulative >=19 "<<positiveCharts<<" base cases "<<relaxedPatterns<<"\n";
 }}
 for(auto[x,v]:hist)cerr<<x.first<<"#"<<x.second<<":"<<v<<" ";cerr<<"\n";
}
