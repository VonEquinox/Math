#include <algorithm>
#include <vector>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
using namespace std;
int P,Q;vector<int>R,C,d,e;int bc(int x){return __builtin_popcount((unsigned)x);}
#include "two_arm_external_common43.hpp"
int main(){
 mt19937 rr(172947);int good=0,special=0,tight=0,sub=0,strictcross=0;
 for(int it=0;it<50000;it++){
 int n=9,m=9+rr()%2;int v[9][12];for(auto&row:v)for(int&x:row)x=-1;
 v[0][0]=1;v[0][1]=0;int nx=4,sy=2,lo=1+rr()%2;int Y=0,X=0;for(int i=1;i<=4;i++){X|=1<<i;v[i][0]=0;}for(int i=5;i<=6;i++){Y|=1<<i;v[i][1]=1;v[i][2]=0;v[i][5]=i==5?0:2;v[i][6]=i==5?2:0;}
 if(lo==1){
  v[1][2]=2;v[1][3]=0;v[2][2]=1;v[2][4]=0;v[2][7]=1;
  for(int i:{3,4}){v[i][3]=2;v[i][4]=2;v[i][7]=0;v[i][5]=3;v[i][6]=0;}v[6][3]=0;
 }else{
  for(int i:{1,2}){v[i][1+i]=2;v[i][4-i]=0;}
  v[3][2]=2;v[3][4]=0;v[3][7]=2;v[4][3]=2;v[4][4]=2;v[4][7]=0;
  for(int j:{5,6})v[j][3]=0;
 }
 for(int i=7;i<n;i++){v[i][0]=1+rr()%5;v[i][1]=1+rr()%5;for(int j=2;j<m;j++)if(rr()%7<3)v[i][j]=rr()%5;}
 for(int j=2;j<m;j++){bool ov=false;for(int i=1;i<=4;i++)ov|=v[i][j]>=0;if(!ov)v[7+rr()%2][j]=1;}
 // Permitted optional positive extras may break a numerical dominance or generate a wide full column; the independent literal tester below checks rather than trusting the construction.
 for(int i=lo+1;i<=4;i++)for(int j=2;j<m;j++)if(v[i][j]<0&&rr()%19==0)v[i][j]=rr()%4;
 // Explicit numerical hypotheses only, not the tested combinatorial lemma: every x blocks each y at a zero of y; each x has a no-free-source marker; numerical Y are genuinely coordinatewise incomparable.
 bool ok=true;vector<int>V(n);int cnt[12]{};
 for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(v[i][j]>=0){V[i]|=1<<j;cnt[j]++;}
 for(int i=1;i<=nx;i++){int uniq=0;
  for(int u=nx+1;u<=nx+sy;u++){bool blocked=0;for(int j=2;j<m;j++)blocked|=v[i][j]>0&&v[u][j]==0;ok&=blocked;int z=V[i]&V[u];if(bc(z)==1)uniq|=z;}
  bool mark=false;for(int a=0;a<m;a++)if(v[i][a]>0&&(!uniq||uniq==1<<a)){bool possible=true;for(int j=1;j<n;j++)if(v[j][a]<0){bool hit=false;for(int k=0;k<m;k++)hit|=v[i][k]==0&&v[j][k]>0;possible&=hit;}mark|=possible;}ok&=mark;
 }
 for(int i=nx+1;i<=nx+sy;i++)for(int j=nx+1;j<i;j++){bool plus=false,minus=false;for(int k=0;k<m;k++)if(v[i][k]>=0&&v[j][k]>=0){plus|=v[i][k]>v[j][k];minus|=v[i][k]<v[j][k];}ok&=plus&&minus;}
 if(!ok)continue;
 // Every external column must meet A if the actual root requires it. Include this elementary hypothesis, independently of the tested condition.
 for(int j=2;j<m;j++){bool hit=false;for(int i=1;i<n;i++)hit|=v[i][0]>=0&&v[i][j]>=0;if(!hit)ok=false;}
 if(!ok)continue;
 int nlow=0;for(int i=1;i<=nx;i++)nlow+=bc(V[i])==3;bool active=*max_element(cnt+2,cnt+m)<nx+sy;
 good++;special+=active&&nlow>0;if(active)for(int i=nx+1;i<=nx+sy;i++)tight+=(bc(V[i])==nlow+3);
 vector<int>rows(n),cols(m);iota(rows.begin(),rows.end(),0);iota(cols.begin(),cols.end(),0);shuffle(rows.begin(),rows.end(),rr);shuffle(cols.begin(),cols.end(),rr);
 for(int tr=0;tr<2;tr++){P=tr?m:n;Q=tr?n:m;vector<int>full(P);int ai=-1,bi=-1,tidx=-1;for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(V[rows[i]]>>cols[j]&1)full[tr?j:i]|=1<<(tr?i:j);
  for(int i=0;i<n;i++)if(!rows[i])tidx=i;for(int j=0;j<m;j++){if(cols[j]==0)ai=j;if(cols[j]==1)bi=j;}
  d.resize(P);e.assign(Q,0);for(int i=0;i<P;i++){d[i]=bc(full[i]);for(int j=0;j<Q;j++)e[j]+=full[i]>>j&1;}
  C.assign(Q,0);R=full;for(int h=1;h<=P;h++){for(int j=0;j<Q;j++)C[j]|=((full[h-1]>>j)&1)<<(h-1);
   if((!tr&&h>tidx)||(tr&&h>max(ai,bi))){if(!externalbudget43::attempt(h,tr,tidx,ai,bi))return cerr<<"FAILED "<<it<<" "<<tr<<" "<<h<<"\n",2;sub++;}
  }
 }}
 cerr<<"NUMERIC "<<good<<" active "<<special<<" tight "<<tight<<" prefixes "<<sub<<"\n";assert(good>40&&special>20&&tight>10);
 cout<<"PASS independently constructed positive/zero matrices with literal strict inequalities, original and transposed partially generated configurations\n";
}
