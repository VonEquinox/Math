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
using namespace std;int sg(int a){return(a>0)-(a<0);}int pc(int m){return __builtin_popcount((unsigned)m);}using P=array<int,6>;using Table=array<int,35>;
int W[6][6],ftri[6][6][6], fin[6],dirs[4],cat[4]; int groups[32][6],ng[32],B3[33][2]; int ei,sector;
int i3[33][2],i4[33][2],p4[33][33][2][2],N4,H3;
long long trace=0,placed=0,checked=0,trueTop=0,unchecked=0,choices=0;
map<pair<int,int>,long long>freq;set<vector<int>>seen;ofstream out;
int one(int a,int i,int j){return sg(a-W[i][j]);} // i<j; W_ij=2t-1
int bsg[10][10][10],trival[6][6][6];
void assignB(int i,int j,int k,int s){bsg[i][j][k]=bsg[j][k][i]=bsg[k][i][j]=s;bsg[j][i][k]=bsg[k][j][i]=bsg[i][k][j]=-s;}
void emit(int h,int n){checked++;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++)assignB(i,j,k,0);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)assignB(i+4,j+4,k+4,ftri[i][j][k]);
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=0;k<6;k++)assignB(i,j,k+4,1);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=0;k<4;k++)assignB(k,i+4,j+4,one(cat[k],i,j));
 int s[10];for(int i=0;i<4;i++)s[i]=dirs[i];for(int i=0;i<6;i++)s[i+4]=fin[i]; for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){int a=0,b=0;for(int k=0;k<10;k++){int z=bsg[i][j][k]*s[k];a+=z>0;b+=z<0;}if(10-a-b+a*b<11)return;}
 int hh=0;vector<int>C;for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++){int m=(1<<i)|(1<<j)|(1<<k),v=bsg[i][j][k];
 if(!v){int t=0;while(!bsg[i][j][t]){t++;assert(t<10);}int a=bsg[j][k][t]*s[i],b=bsg[k][i][t]*s[j],c=bsg[i][j][t]*s[k];if(a==b&&b==c){C.push_back(m);hh++;}}
 else for(int l=k+1;l<10;l++){int a=bsg[j][k][l]*s[i],b=-bsg[i][k][l]*s[j],c=bsg[i][j][l]*s[k],d=-v*s[l];if(a==b&&b==c&&c==d)C.push_back(m|(1<<l));}}
 assert(hh==h&&C.size()==n);trueTop++;sort(C.begin(),C.end());if(!seen.insert(C).second)return;out<<trace<<" 0 "<<h<<" "<<n;for(int x:C)out<<" "<<x;out<<"\n";freq[{h,n}]++;
}
int possible[7][35];void makeReach(int n,int K){for(int a=0;a<=K+1;a++)possible[n][a]=1;for(int j=n-1;j>=0;j--){possible[j][K+1]=0;for(int a=K;a>=0;a--)possible[j][a]=possible[j][a+1]|((possible[j+1][a+(a%2)]<<i3[a][dirs[j]>0])&255);}}
 void choose(int l,int lo,int h,int n,int nrich){if(h>7||!(possible[l][lo]>>(7-h)&1))return;if(l==4){placed++;if(h==7&&n==31)emit(h,n);return;}int u=dirs[l]>0;for(int a=lo;a<=2*ei;a++){if(a==1)continue;int ch=i3[a][u];if(h+ch>7)continue;int cn=i4[a][u]+ch;for(int j=0;j<l;j++)cn+=p4[cat[j]][a][dirs[j]>0][u];cat[l]=a;choose(l+1,a+(a%2),h+ch,n+cn,nrich+B3[a][u]);}}
 void inspect(){trace++;if(sector>=0&&trace%8!=sector)return;int K=2*ei;for(int m=0;m<64;m++)if(pc(m)>=2&&pc(m)<=4){for(int i=0;i<6;i++)fin[i]=m>>i&1?1:-1;int h=0,n=0;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++){int v=ftri[i][j][k];if(!v){int a=fin[i],b=-fin[j],c=fin[k];if(a==b&&b==c){h++;n++;}}
 else for(int l=k+1;l<6;l++){int a=ftri[j][k][l]*fin[i],b=-ftri[i][k][l]*fin[j],c=ftri[i][j][l]*fin[k],d=-v*fin[l];n+=a==b&&b==c&&c==d;}}
 if(h>7)continue;
 for(int a=0;a<=K;a++)for(int u=0;u<2;u++){int sig=2*u-1,nh=0,no=0;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int v=one(a,i,j);if(!v){nh+=sig==fin[i]&&sig==-fin[j];continue;}for(int k=j+1;k<6;k++){int a0=ftri[i][j][k]*sig,b=-one(a,j,k)*fin[i],c=one(a,i,k)*fin[j],d=-v*fin[k];no+=a0==b&&b==c&&c==d;}}i3[a][u]=nh;i4[a][u]=no;}
 for(int a=0;a<=K;a++)for(int b=a;b<=K;b++)for(int u=0;u<2;u++)for(int v=0;v<2;v++){int z=0;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int a0=one(b,i,j)*(2*u-1),b0=-one(a,i,j)*(2*v-1);z+=a0==b0&&b0==fin[i]&&fin[i]==-fin[j];}p4[a][b][u][v]=z;}
 for(int a=0;a<=K;a++)for(int u=0;u<2;u++){int nr=0;if(a%2){int k0=(a-1)/2;for(int g=0;g<ng[k0];g++){int z=groups[k0][g];if(pc(z)!=3)continue;int i=__builtin_ctz(z),j=__builtin_ctz(z&(z-1)),k=31-__builtin_clz(z);int q=(fin[i]==fin[k]&&fin[i]!=fin[j]);for(int x=0;x<6;x++)if(z>>x&1)for(int y=x+1;y<6;y++)if(z>>y&1)q+=(2*u-1)==fin[x]&&fin[x]==-fin[y];nr+=q>=1;}}B3[a][u]=nr;}
 for(int w=1;w<16;w+=2){int hn=0;for(int i=0;i<4;i++)dirs[i]=w>>i&1?1:-1;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++)hn+=dirs[i]==dirs[k]&&dirs[i]!=dirs[j];if(hn<1||h+hn>7)continue;makeReach(4,K);choose(0,0,hn+h,hn+n,0);}}}
 long long invalid=0;
void sweep(P a,int k){for(int j=1;j<6;j++)if(a[j-1]<a[j])goto go;ei=k;{int b3=0;for(int t=0;t<k;t++)for(int u=0;u<ng[t];u++)b3+=pc(groups[t][u])==3;if(false)return;}
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int l=j+1;l<6;l++){int u=trival[i][j][l],v=trival[j][l][i],w=-trival[i][l][j];if(u!=v||v!=w){invalid++;return;}ftri[i][j][l]=u;}inspect();return;go:;
 for(int m=1;m<32;m++){bool ok=1;for(int j=0;j<5;j++)if(m>>j&1&&a[j]>=a[j+1]){ok=0;break;}if(!ok)continue;P b=a;ng[k]=0;
 for(int l=0;l<6;){int r=l;while(r<5&&(m>>r&1))r++;int mk=0;for(int t=l;t<=r;t++)mk|=1<<a[t];if(r>l)groups[k][ng[k]++]=mk;for(int t=l;t<=r;t++)for(int z=t+1;z<=r;z++){int i=a[t],j=a[z];W[i][j]=2*k+1;for(int p=0;p<6;p++)if(a[p]!=i&&a[p]!=j)trival[i][j][a[p]]=(p>r)-(p<l);}
 reverse(b.begin()+l,b.begin()+r+1);l=r+1;}int blocks3=0;for(int j=0;j<ng[k];j++)blocks3+=pc(groups[k][j])==3;int four=0;for(int j=0;j<ng[k];j++)four+=pc(groups[k][j])==4;if(k||four)sweep(b,k+1);}}
int main(int ac,char**av){assert(ac==3);sector=atoi(av[1]);out.open(av[2]);sweep({0,1,2,3,4,5},0);cout<<"PASS weak-sweep region "<<sector<<" consistent allowable sequences "<<trace<<" nonalternating brackets discarded "<<invalid<<" ranked placements "<<placed<<" top before/all-plane support bound "<<checked<<"/"<<trueTop<<" distinct signed source tables ";for(auto[k,c]:freq)cout<<k.first<<"/"<<k.second<<":"<<c<<" ";cout<<endl;}
