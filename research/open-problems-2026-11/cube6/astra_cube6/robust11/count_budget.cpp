// Independent global-labelled pre-check. Coefficients of products of geometric series on F_5^7.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;const int G=78125;int D[G][7],shft[128][G],f5[7];U PE[7][G],TR[14][G];int add(int x,const int*y){int v=0;for(int i=0;i<7;i++)v+=f5[i]*((D[x][i]+y[i])%5);return v;}
int main(){for(int i=0;i<7;i++)f5[i]=i?f5[i-1]*5:1;for(int x=0;x<G;x++)for(int i=0;i<7;i++)D[x][i]=x/f5[i]%5;
 PE[0][0]=TR[0][0]=1;for(int m=1;m<128;m++){int k=__builtin_popcount((unsigned)m),Z[7]={};if(k!=2&&k!=3)continue;for(int i=0;i<7;i++)Z[i]=m>>i&1;auto ar=k==2?PE:TR;for(int x=0;x<G;x++)shft[m][x]=add(x,Z);for(int n=1;n<=(k==2?6:13);n++)for(int x=0;x<G;x++)ar[n][shft[m][x]]+=ar[n-1][x];}
 for(int B=0;B<=6;B++){int C=13-2*B,cap=85-5*B;U tot=0,by[3]{};for(int A=0;30*A<=cap;A++)for(int J=0;30*A+35*J<=cap;J++){if((cap-30*A-35*J)%10)continue;int aa[7]{};auto rec=[&](auto&&self,int i,int n)->void{if(i<7){for(int v=0;v<=n;v++)aa[i]=v,self(self,i+1,n-v);return;}if(n)return;int off[7];for(int i=0;i<7;i++){int x=-10+B-C+4*A+2*aa[i]+5*J;assert(x%2==0);off[i]=((i==0)-x/2+100)%5;}for(int x=0;x<G;x++)if(PE[B][x]){int y=add(x,off);U t=PE[B][x]*TR[C][y];tot+=t;by[A]+=t;}};rec(rec,0,A);}
 cout<<"B "<<B<<" C "<<C<<" all labelled residue-admissible fixed singleton incl. distinct marked 5-planes "<<tot<<" by A="<<by[0]<<","<<by[1]<<","<<by[2]<<endl;}return 0;}
