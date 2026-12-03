// Exact nonzero-absolute-value projective normal catalogue for 8D. No lookup, only Hadamard |a_i|<=32.
#include <bits/stdc++.h>
using namespace std;int w[9],dp[8][232],sx[128],inv[127];long long npre,ns,ranktests,full;ofstream out;
bool rk8(const vector<int>&A,const vector<int>&B){int p[8][8]{},r=0;for(int b=0;b<2;b++)for(int x:b?B:A){int v[8];x+=128*b;for(int k=0;k<8;k++)v[k]=x>>k&1;for(int i=0;i<8;i++)if(v[i]){
if(p[i][i]){int t=v[i];for(int j=i+1;j<8;j++)v[j]=(v[j]-t*p[i][j]%127+127)%127;v[i]=0;}else{int t=inv[v[i]];for(int j=i;j<8;j++)p[i][j]=t*v[j]%127;if(++r==8)return true;break;}}}return false;}
void last(int total,int g){npre++;bool init=false;vector<int> occ[225],empty;for(int p=w[6];p<=32;p++){w[7]=p;int gp=gcd(g,p);for(int q=p+((total+p-p)&1);q<=32;q+=2){int t=(total+p-q)/2;if(t<0)continue;ns++;if(gcd(gp,q)!=1||dp[7][t]+(t>=p?dp[7][t-p]:0)<8)continue;
 if(!init){for(int i=0;i<128;i++)occ[sx[i]].push_back(i);init=true;}ranktests++;if(!rk8(occ[t],t>=p?occ[t-p]:empty))continue;w[8]=q;full++;for(int i=0;i<9;i++)out<<w[i]<<(i==8?'\n':' ');}}}
void rec(int k,int lo,int t,int g){if(k==7){last(t,g);return;}for(int p=lo;p<=32;p++){w[k]=p;for(int i=0;i<=t+p;i++)dp[k+1][i]=(i<=t?dp[k][i]:0)+(i>=p?dp[k][i-p]:0);for(int x=0;x<(1<<k);x++)sx[x+(1<<k)]=sx[x]+p;rec(k+1,p,t+p,gcd(g,p));}}
int main(int ac,char**av){out.open(av[1]);dp[0][0]=1;for(int i=1;i<127;i++)for(int j=1;j<127;j++)if(i*j%127==1)inv[i]=j;rec(0,1,0,0);cerr<<"positive seven prefixes "<<npre<<" candidate last pairs "<<ns<<" rank tests "<<ranktests<<" full rank positive-abs normals "<<full<<'\n';}
