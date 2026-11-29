// Compute exact unoriented/equally oriented layer ratios for all augmented unit types by integer partition.
// Output native binary of signed 64 integers for fraction-free feature numerators; denominators C(N,t).
#include<bits/stdc++.h>
using namespace std;using I=long long;int N,r,h,m,B[80];I C[80][80];
void emit(int l){int z=0;for(int i=0;i<l;i++)z+=B[i]==1;if(N-z<r)return;I dp[72][72]{};dp[0][0]=1;int h=0,jx=0;for(int i=0;i<l;i++){int q=B[i];for(int j=min(i,m-2);j>=0;j--){for(int t=0;t<=min(h,m-1-q);t++)dp[j+1][t+q]+=dp[j][t];}h+=q;}
 I line[150];line[0]=l;for(int i=0;i<l;i++)line[i+1]=B[i];
 for(int t=1;t<=m;t++){I v=0;for(int j=0;j<=min(l,t);j++)v+=dp[j][t-1]*C[N-l][t-j];line[t+l]=v;}
 fwrite(line+1+l,sizeof(I),m,stdout);}
void go(int s,int hi,int l){if(s==0){emit(l);return;}for(int i=min(s,hi);i>=1;i--){B[l]=i;go(s-i,i,l+1);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);m=N/2;assert(N<=63&&r>=2);for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}go(N-2,N-2,0);}
