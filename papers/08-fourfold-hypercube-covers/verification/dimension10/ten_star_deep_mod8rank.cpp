// Replayed independently of the 8-dimensional true-maximal catalog.
// q true units, u true zeros, other coefficients unequal to either 0 or 1.
#include<bits/stdc++.h>
using namespace std;int W[]={0,120,28,7,3,2},q,u,m,p,T,a[11],K[1024][12],P[1024],lowbit[1024],wt[1024],sc[1024],n=0;long long full=0,pass=0;
int choose(int n,int k){int z=1;for(int j=0;j<k;j++)z=z*(n-j)/(j+1);return z;}
void rec(int j,int ceiling,int left){if(j==m-1){int v=left%p;if(v<0)v+=p;if(v>ceiling)return;a[j]=v;full++;int val=0;for(int b=0;b<n;b++){if(b)sc[b]=sc[P[b]]+a[lowbit[b]];int h=(1-sc[b])%p;if(h<0)h+=p;if(h<=q)val+=K[b][h];}if(val>=T){ // true even denominator: test all physical even parity restrictions by a FWHT
 int g[1024],orig[1024],hval[1024];for(int b=0;b<n;b++){int h=(1-sc[b])%p;if(h<0)h+=p;g[b]=orig[b]=(h<=q?K[b][h]:0);hval[b]=h;}
 for(int j=1;j<n;j*=2)for(int i=0;i<n;i+=2*j)for(int x=0;x<j;x++){int a=g[i+x],b=g[i+x+j];g[i+x]=a+b;g[i+x+j]=a-b;}
 int best=0;for(int z=1;z<n&&best<T;z++){int c=__builtin_popcount((unsigned)z);if(c+c%2<4||(g[0]+g[z])/2<T)continue;int w[1024];for(int b=0;b<n;b++){int u=__builtin_popcount((unsigned)(z&b));w[b]=(u&1)?0:(u&2)?-orig[b]:orig[b];}
for(int j=1;j<n;j*=2)for(int i=0;i<n;i+=2*j)for(int x=0;x<j;x++){int a=w[i+x],b=w[i+x+j];w[i+x]=a+b;w[i+x+j]=a-b;}
for(int y=0;y<n&&best<T;y++){int f=((g[0]+g[z])/2+w[y])/2;if(f<T)continue;
// Real RHS a multiple of 4. Last outsider coefficient determined by minus sum modulo4.
int last=(-c-2*__builtin_popcount((unsigned)y))&3;
if(__builtin_popcount((unsigned)(z|y))+(last!=0)<6)continue;
int w3[1024];for(int b=0;b<n;b++){int a=__builtin_popcount((unsigned)(z&b))+2*__builtin_popcount((unsigned)(y&b));w3[b]=(a&3)?0:((a&4)?-orig[b]:orig[b]);}for(int j=1;j<n;j*=2)for(int i=0;i<n;i+=2*j)for(int x=0;x<j;x++){int a=w3[i+x],b=w3[i+x+j];w3[i+x]=a+b;w3[i+x+j]=a-b;}for(int z2=0;z2<n&&best<T;z2++){int f3=(f+w3[z2])/2;if(f3<T)continue;int last3=(-c-2*__builtin_popcount((unsigned)y)-4*__builtin_popcount((unsigned)z2))&7;if(__builtin_popcount((unsigned)(z|y|z2))+(last3!=0)<7)continue;
int R=0,B[10][10]={};for(int b=1;b<n&&R<m-1;b++){int u=__builtin_popcount((unsigned)(z&b));if(!orig[b]||((u+2*__builtin_popcount((unsigned)(y&b))+4*__builtin_parity((unsigned)(z2&b)))&7))continue;int rr[10];for(int i=0;i<m-1;i++)rr[i]=b>>i&1;for(int i=0;i<m-1;i++)if(rr[i]){if(!B[i][i]){int inv=1,base=rr[i],exp=1007;while(exp){if(exp&1)inv=inv*base%1009;exp>>=1;base=base*base%1009;}for(int j=i;j<m-1;j++)B[i][j]=rr[j]*inv%1009;R++;break;}int k=rr[i];for(int j=i;j<m-1;j++)rr[j]=(rr[j]+1009-k*B[i][j]%1009)%1009;}}if(R==m-1)best=f3;}}}if(best<T)return;
 pass++;cout<<best;for(int b=0;b<m;b++)cout<<' '<<a[b];cout<<'\n';}return;}for(a[j]=0;a[j]<=ceiling;a[j]++)rec(j+1,a[j],left-a[j]);}
int main(int ac,char**av){q=atoi(av[1]);u=atoi(av[2]);p=atoi(av[3]);T=atoi(av[4]);m=11-q-u;n=1<<(m-1);for(int b=0;b<n;b++){if(b){P[b]=b&(b-1);lowbit[b]=__builtin_ctz((unsigned)b);wt[b]=1+wt[P[b]];}
for(int h=0;h<=q;h++){if((wt[b]==1&&(h==0||h==1))||(wt[b]==m-1&&(q-h==0||q-h==1)))continue;for(int j=0;j<=u;j++){int k=min(wt[b]+h+j,11-wt[b]-h-j);if(k)K[b][h]+=choose(q,h)*choose(u,j)*W[k];}}}
rec(0,p-1,2-q);cerr<<"mod "<<q<<' '<<u<<' '<<p<<" sum-admissible "<<full<<" high "<<pass<<endl;}
