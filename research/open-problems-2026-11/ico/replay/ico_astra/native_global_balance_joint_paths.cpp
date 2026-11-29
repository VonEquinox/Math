// Each native primitive coefficient is exactly 4 phi^e, e=0 or 1.
// Private cells fix a log(phi) row-minus-column potential on their forest;
// every connected forced path is summed across ALL labels at each cell.
// True labels are not forced positive merely by a maximal rectangle.
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <fstream>
#include <vector>
#include <set>
using namespace std;using L=long long;using B=unsigned;struct F{L a,b;};F powphi(int k){F r{1,0};while(k>0){r={r.b,r.a+r.b};k--;}while(k<0){r={r.b-r.a,r.a};k++;}return r;}int sign(F v){L a=v.a,b=v.b,t=2*a+b;if(!b)return(a>0)-(a<0);if(!t||(t>0)==(b>0))return (b>0)-(b<0);assert(abs(t)<10000000&&abs(b)<10000000);return (t*t>5*b*b)?(t>0?1:-1):(b>0?1:-1);}
struct UF{int p[42],w[42];UF(){for(int i=0;i<42;i++){p[i]=i;w[i]=0;}}int find(int n){if(n==p[n])return n;int v=p[n];p[n]=find(v);w[n]+=w[v];return p[n];}bool eq(int a,int b,int e){int i=find(a),j=find(b),delta=e-w[a]+w[b];if(i==j)return !delta;p[i]=j;w[i]=delta;return 1;}};
int S[30],E[12][30],A[8],src[12][30];int eval(int n,B J){UF d[8];for(int j=0;j<30;j++)if(J>>j&1){for(int m=S[j];m;m&=m-1){int i=__builtin_ctz(m),u=0;for(int k=0;k<n;k++)if((A[k]&S[j])==A[k]&&(A[k]>>i&1))u|=1<<k;assert(u);src[i][j]=u;if((u&(u-1))==0&&!d[__builtin_ctz(u)].eq(i,12+j,E[i][j]))return 1;}}
 for(int j=0;j<30;j++)if(J>>j&1)for(int m=S[j];m;m&=m-1){int i=__builtin_ctz(m);F x=powphi(E[i][j]);int unknown=0;for(int a=src[i][j];a;a&=a-1){auto&z=d[__builtin_ctz(a)];if(z.find(i)!=z.find(12+j)){unknown++;continue;}F v=powphi(z.w[i]-z.w[12+j]);x.a-=v.a;x.b-=v.b;}int s=sign(x);if(s<0||(!unknown&&s>0))return 2;}return 0;}
int main(int ac,char**av){ifstream f(av[1]),g(av[2]);ofstream fout(av[3]);for(int j=0;j<30;j++){f>>S[j];for(int i=0;i<12;i++)f>>E[i][j];}int n;B J;L cnt[8][8][3]{};while(g>>n>>J){for(int k=0;k<n;k++)g>>A[k];int sz=__builtin_popcount(J);for(B j=J;j;j=(j-1)&J){int u=__builtin_popcount(j);if(u<n)continue;auto x=eval(n,j);cnt[n][u][x]++;if(!x){fout<<n<<" "<<j;for(int k=0;k<n;k++)fout<<" "<<A[k];fout<<endl;}}}for(int i=3;i<=6;i++)for(int j=i;j<=7;j++)if(cnt[i][j][0]+cnt[i][j][1]+cnt[i][j][2])cout<<i<<" labels / "<<j<<" completed physical columns: survive "<<cnt[i][j][0]<<" blocked private cycles "<<cnt[i][j][1]<<" blocked joint path capacity/fill "<<cnt[i][j][2]<<endl;}
