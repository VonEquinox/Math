// Replayed independently of the 8-dimensional true-maximal catalog.
// q true units, u true zeros, other coefficients unequal to either 0 or 1.
#include<bits/stdc++.h>
using namespace std;int W[]={0,10000,1360,605,239,108},q,u,m,p,T,a[11],K[1024][12],P[1024],lowbit[1024],wt[1024],sc[1024],n=0;long long full=0,pass=0;
int choose(int n,int k){int z=1;for(int j=0;j<k;j++)z=z*(n-j)/(j+1);return z;}
void rec(int j,int ceiling,int left){if(j==m-1){int v=left%p;if(v<0)v+=p;if(v>ceiling)return;a[j]=v;full++;int val=0;for(int b=0;b<n;b++){if(b)sc[b]=sc[P[b]]+a[lowbit[b]];int h=(1-sc[b])%p;if(h<0)h+=p;if(h<=q)val+=K[b][h];}if(val>=T){pass++;cout<<val;for(int b=0;b<m;b++)cout<<' '<<a[b];cout<<'\n';}return;}for(a[j]=0;a[j]<=ceiling;a[j]++)rec(j+1,a[j],left-a[j]);}
int main(int ac,char**av){q=atoi(av[1]);u=atoi(av[2]);p=atoi(av[3]);T=atoi(av[4]);m=11-q-u;n=1<<(m-1);for(int b=0;b<n;b++){if(b){P[b]=b&(b-1);lowbit[b]=__builtin_ctz((unsigned)b);wt[b]=1+wt[P[b]];}
for(int h=0;h<=q;h++){if((wt[b]==1&&(h==0||h==1))||(wt[b]==m-1&&(q-h==0||q-h==1)))continue;for(int j=0;j<=u;j++){int k=min(wt[b]+h+j,11-wt[b]-h-j);if(k)K[b][h]+=choose(q,h)*choose(u,j)*W[k];}}}
rec(0,p-1,2-q);cerr<<"mod "<<q<<' '<<u<<' '<<p<<" sum-admissible "<<full<<" high "<<pass<<endl;}
