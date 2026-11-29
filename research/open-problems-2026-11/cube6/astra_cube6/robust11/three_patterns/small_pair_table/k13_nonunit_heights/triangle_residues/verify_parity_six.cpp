// All 15 independent triangle observations, integer objective sum bound 10; no symmetry, no numerical solver, no bounds on individual d.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std; using Row=array<int,15>;
int ei[6][6],eg[15][2],tri[20][3],obs[15],other[5],counted=0,actual=0,freq[3][4]{},inp[15]{},XS[15][15]{},TV[5][15]{},sixX[15]{},z[5]{},lim=10;
int F(int r,int s){int t=6-s;return r==0?-s*t+2*s:r==1?(s?s*t:2*(t/2)):s*t+2*(s*s/4+t*t/4);}
bool anc(int x,int y){return (x==0)||(x==1&&y==2);}
void init(){int a=0,b=0,oa=0,ob=10,oc=0;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){ei[i][j]=ei[j][i]=a;eg[a][0]=i;eg[a++][1]=j;}
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++){tri[b][0]=i;tri[b][1]=j;tri[b][2]=k;if(k<5)obs[oa++]=b;else if(anc(i,j))obs[ob++]=b;else other[oc++]=b;b++;}assert(a==15&&b==20&&oa==10&&ob==15&&oc==5);
 for(int g=0;g<15;g++){int B[20]{},S=0,d[5]{},c[5][5]{},X[6][6]{},v[5][5]{};B[obs[g]]=1;
  for(int f=0;f<10;f++){int t=obs[f];S+=B[t];for(int i:tri[t]){d[i]+=B[t];for(int j:tri[t])if(i<j)c[i][j]+=B[t];}}
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)X[i][j]=X[j][i]=6*c[i][j]-3*(d[i]+d[j])+2*S;
  for(int h=10;h<15;h++){int t=obs[h];v[tri[t][0]][tri[t][1]]=B[t];}
  int a0=6*(v[0][1]+v[0][2]-v[1][2])-X[0][1]-X[0][2]+X[1][2];assert(a0%2==0);X[0][5]=a0/2;
  for(int j=1;j<5;j++)X[j][5]=6*v[0][j]-X[0][j]-X[0][5];
  for(int e=0;e<15;e++)XS[g][e]=X[eg[e][0]][eg[e][1]];
  for(int h=0;h<5;h++){auto&t=tri[other[h]];TV[h][g]=X[t[0]][t[1]]+X[t[0]][t[2]]+X[t[1]][t[2]];}
  for(int h=0;h<15;h++){auto&t=tri[obs[h]];assert(X[t[0]][t[1]]+X[t[0]][t[2]]+X[t[1]][t[2]]==6*(g==h));}
 }}
void leaf(int n){counted++;for(int h=0;h<5;h++){if(z[h]%6||z[h]<0)return;n+=z[h]/6;}if(n>lim)return;actual++;for(int r=0;r<3;r++){
 bool okay=true;int D[15],pm=0;for(int e=0;e<15;e++){int v=2*r-sixX[e];if(v%3){okay=false;break;}D[e]=v/3;if(eg[e][0]==0&&D[e]%2)pm|=1<<eg[e][1];}if(!okay)continue;
 for(int e=0;e<15;e++){int i=eg[e][0],j=eg[e][1];if(bool(D[e]%2)!=bool(((pm>>i)^(pm>>j))&1)){okay=false;break;}}if(!okay)continue;int s=min(__builtin_popcount(unsigned(pm)),6-__builtin_popcount(unsigned(pm)));int lhs=0;for(int x:D)lhs+=x;assert(lhs<=F(r,s));if(lhs!=F(r,s))continue;
 // Fixed exact named bipartition A={0,...,s-1}. pm denotes vertices opposite label 0.
 if((s==0&&pm!=0)||(s>0&&pm!=(63^((1<<s)-1))))continue;freq[r][s]++;printf("row %d %d",r,s);for(int x:D)printf(" %d",x);printf("\n");}}
void walk(int i,int rem){if(i==15){leaf(lim-rem);return;}for(int k=0;k<=rem;k++){walk(i+1,rem-k);if(k==rem)break;for(int e=0;e<15;e++)sixX[e]+=XS[i][e];for(int h=0;h<5;h++)z[h]+=TV[h][i];}for(int e=0;e<15;e++)sixX[e]-=rem*XS[i][e];for(int h=0;h<5;h++)z[h]-=rem*TV[h][i];}
int main(){init();for(int r=0;r<3;r++)for(int s=0;s<=3;s++)assert(20*r-2*F(r,s)<=lim);walk(0,lim);assert(counted==3268760);fprintf(stderr,"PASS all %d labelled independent observations, %d exact full triangle arrays with sum at most %d\n",counted,actual,lim);for(int r=0;r<3;r++){for(int s=0;s<=3;s++)fprintf(stderr," %d",freq[r][s]);fprintf(stderr,"\n");}return 0;}
