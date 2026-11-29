// Exhaustive REAL-line-sweep relaxation for 5 points at infinity + 5 distinct finite points. Each finite pair crosses once in a half turn; equal-projection blocks at each event reverse together. Nonstretchable weak allowable sequences are retained (a safe relaxation). Full bracket covariance is independently checked on every actual reified survivor before output.
#include <cstdio>
#include <array>
#include <algorithm>
#include <vector>
#include <set>
#include <map>
#include <fstream>
#include <cstdint>
#include <cassert>
#include <iostream>
using namespace std;int sg(int a){return(a>0)-(a<0);}int pc(int m){return __builtin_popcount((unsigned)m);}using P=array<int,5>;using Table=array<int,35>;
int W[5][5],ftri[5][5][5], fin[5],dirs[5],cat[5]; int ei,sector;
int i3[23][2],i4[23][2],p4[23][23][2][2],N4,H3;
long long trace=0,placed=0,checked=0,trueTop=0,unchecked=0,choices=0;
map<pair<int,int>,long long>freq;set<vector<int>>seen;ofstream out;
int one(int a,int i,int j){return sg(a-W[i][j]);} // i<j; W_ij=2t-1
int bsg[10][10][10],trival[5][5][5];
void assignB(int i,int j,int k,int s){bsg[i][j][k]=bsg[j][k][i]=bsg[k][i][j]=s;bsg[j][i][k]=bsg[k][j][i]=bsg[i][k][j]=-s;}
void emit(int h,int n){checked++;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++){assignB(i,j,k,0);assignB(i+5,j+5,k+5,ftri[i][j][k]);}
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=0;k<5;k++){assignB(i,j,k+5,1);assignB(k,i+5,j+5,one(cat[k],i,j));}
 int s[10];for(int i=0;i<5;i++){s[i]=dirs[i];s[i+5]=fin[i];}
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){int a=0,b=0;for(int k=0;k<10;k++){int z=bsg[i][j][k]*s[k];a+=z>0;b+=z<0;}if(10-a-b+a*b<11)return;}
 int hh=0;vector<int>C;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){int m=(1<<i)|(1<<j)|(1<<k),v=bsg[i][j][k];
 if(!v){int t=0;while(!bsg[i][j][t]){t++;assert(t<10);}int a=bsg[j][k][t]*s[i],b=bsg[k][i][t]*s[j],c=bsg[i][j][t]*s[k];if(a==b&&b==c){C.push_back(m);hh++;}}
 else for(int l=k+1;l<10;l++){int a=bsg[j][k][l]*s[i],b=-bsg[i][k][l]*s[j],c=bsg[i][j][l]*s[k],d=-v*s[l];if(a==b&&b==c&&c==d)C.push_back(m|(1<<l));}}
 assert(hh==h&&C.size()==n);trueTop++;sort(C.begin(),C.end());if(!seen.insert(C).second)return;out<<trace<<" 0 "<<h<<" "<<n;for(int x:C)out<<" "<<x;out<<"\n";freq[{h,n}]++;
}
int possible[7][35];void makeReach(int n,int K){for(int a=0;a<=K+1;a++)possible[n][a]=1;for(int j=n-1;j>=0;j--){possible[j][K+1]=0;for(int a=K;a>=0;a--)possible[j][a]=possible[j][a+1]|((possible[j+1][a+(a%2)]<<i3[a][dirs[j]>0])&255);}}
 void choose(int l,int lo,int h,int n){if(h>6||!(possible[l][lo]>>(6-h)&1))return;if(l==5){placed++;if(h==6&&n==34){emit(h,n);}return;}for(int a=lo;a<=2*ei&&(!l?a<=1:true);a++){int u=dirs[l]>0,ch=i3[a][u];if(h+ch>7)continue;int cn=i4[a][u]+ch;for(int j=0;j<l;j++)cn+=p4[cat[j]][a][dirs[j]>0][u];cat[l]=a;choose(l+1,a+(a%2),h+ch,n+cn);}}
void inspect(){trace++;if(sector>=0&&trace%8!=sector)return;int K=2*ei;for(int m=0;m<32;m++)if(pc(m)==2||pc(m)==3){for(int i=0;i<5;i++)fin[i]=m>>i&1?1:-1;int h=0,n=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++){int v=ftri[i][j][k];if(!v){int a=fin[i],b=-fin[j],c=fin[k];if(a==b&&b==c){h++;n++;}}
 else for(int l=k+1;l<5;l++){int a=ftri[j][k][l]*fin[i],b=-ftri[i][k][l]*fin[j],c=ftri[i][j][l]*fin[k],d=-v*fin[l];n+=a==b&&b==c&&c==d;}}
 if(h>7)continue;
 for(int a=0;a<=K;a++)for(int u=0;u<2;u++){int sig=2*u-1,nh=0,no=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int v=one(a,i,j);if(!v){nh+=sig==fin[i]&&sig==-fin[j];continue;}for(int k=j+1;k<5;k++){int a0=ftri[i][j][k]*sig,b=-one(a,j,k)*fin[i],c=one(a,i,k)*fin[j],d=-v*fin[k];no+=a0==b&&b==c&&c==d;}}i3[a][u]=nh;i4[a][u]=no;}
 for(int a=0;a<=K;a++)for(int b=a;b<=K;b++)for(int u=0;u<2;u++)for(int v=0;v<2;v++){int z=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int a0=one(b,i,j)*(2*u-1),b0=-one(a,i,j)*(2*v-1);z+=a0==b0&&b0==fin[i]&&fin[i]==-fin[j];}p4[a][b][u][v]=z;}
 // Five positive collinear triples on the infinity carrier of size five are forced by either sharp target profile. This has just 2 opposite oriented signs (+-+-+ and its global reversal).
 for(int mask=1;mask<32;mask+=2){int hi=0;for(int i=0;i<5;i++)dirs[i]=mask>>i&1?1:-1;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++)hi+=dirs[i]==dirs[k]&&dirs[i]!=dirs[j];if(hi<=0||hi+h>7)continue;makeReach(5,K);choose(0,0,hi+h,hi+n);}}}
long long invalid=0;
void sweep(P a,int k){for(int j=1;j<5;j++)if(a[j-1]<a[j])goto go;ei=k;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int l=j+1;l<5;l++){int u=trival[i][j][l],v=trival[j][l][i],w=-trival[i][l][j];if(u!=v||v!=w){invalid++;return;}ftri[i][j][l]=u;}inspect();return;go:;
 for(int m=1;m<16;m++){bool ok=1;for(int j=0;j<4;j++)if(m>>j&1&&a[j]>=a[j+1]){ok=0;break;}if(!ok)continue;P b=a;
 for(int l=0;l<5;){int r=l;while(r<4&&(m>>r&1))r++;for(int t=l;t<=r;t++)for(int z=t+1;z<=r;z++){int i=a[t],j=a[z];W[i][j]=2*k+1;for(int p=0;p<5;p++)if(a[p]!=i&&a[p]!=j)trival[i][j][a[p]]=(p>r)-(p<l);}
 reverse(b.begin()+l,b.begin()+r+1);l=r+1;}sweep(b,k+1);}}
int main(int ac,char**av){assert(ac==3);sector=atoi(av[1]);out.open(av[2]);int maxcnt=0,nmax=0;for(int i=0;i<32;i++){int c=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int z=b+1;z<5;z++)c+=((i>>a&1)==(i>>z&1))&&((i>>a&1)!=(i>>b&1));if(c==5){assert(i==10||i==21);nmax++;}maxcnt=max(maxcnt,c);}assert(maxcnt==5&&nmax==2);sweep({0,1,2,3,4},0);cout<<"PASS weak-sweep region "<<sector<<" consistent allowable sequences "<<trace<<" nonalternating brackets discarded "<<invalid<<" ranked placements "<<placed<<" top before/all-plane support bound "<<checked<<"/"<<trueTop<<" distinct signed source tables ";for(auto[k,c]:freq)cout<<k.first<<"/"<<k.second<<":"<<c<<" ";cout<<endl;}
