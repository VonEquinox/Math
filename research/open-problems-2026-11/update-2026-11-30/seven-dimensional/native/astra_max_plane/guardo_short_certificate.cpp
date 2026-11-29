/* C++17 standalone Guardo–Van Tuyl 7x7/37 certificate, no dependencies.
   Intrinsic mathematical input: the 48-point Cartesian set (S x T)\{(0,0)}, and m=37. Its omitted affine point is not constrained. Native columns of the small Cauchy/Hasse matrix are (ell_x,ell_y) in total-degree then x-exponent order; rows are (u,v,i) in lex order. See GUARDO_VAN_TUYL_COUNTEREXAMPLE_ZH.md for equivalence/necessary condition.
*/
#include <cstdio>
#include <array>
#include <vector>
#include <algorithm>
using namespace std;constexpr int P=251,H=36,K=666; using A=array<int,H+1>;using V=vector<int>;
int inv(int x){int y=1;for(int e=P-2;e;e>>=1,x=x*x%P)if(e&1)y=y*x%P;return y;}
auto inverse_powers(V roots){array<array<int,6>,H+1> out{}; out[0][0]=1;
 for(int t=1;t<=H;t++){A f{};f[0]=1;for(int c:roots){A g{};g[0]=1;for(int n=1;n<=t;n++)g[n]=g[n-1]*(t+n-1)%P*c%P*inv(n)%P;A z{};for(int n=0;n<=t;n++)for(int j=0;j<=n;j++)z[n]=(z[n]+f[j]*g[n-j])%P;f=z;}
 for(int i=1;i<=min<int>(5,t);i++)out[t][i]=i*inv(t)%P*f[t-i]%P;}return out;}
void run(V U,V W,bool coords){if(coords){for(auto &a:U)a=inv(a);for(auto &a:W)a=inv(a);}auto X=inverse_powers(U),Y=inverse_powers(W);using R=array<unsigned char,K>;vector<R>M;M.reserve(670);for(int u=0;u<=5;u++)for(int v=0;u+v<=5;v++)if(u+v)for(int i=u;i<=H-v;i++){R r{};int j=0;for(int s=0;s<H;s++)for(int l=0;l<=s;l++,j++)if(i>=l&&H-i>=s-l)r[j]=X[i-l][u]*Y[H-i-s+l][v]%P;M.push_back(r);}int rank=0,det=1;M.resize(K);for(int j=0;j<K;j++){int i=rank;while(i<K&&!M[i][j])i++;if(i==K)continue;if(i!=rank){swap(M[i],M[rank]);det=P-det;}auto &q=M[rank];int a=q[j];det=det*a%P;for(int i=rank+1;i<K;i++)if(M[i][j]){int c=(P-M[i][j])*inv(a)%P;for(int l=j;l<K;l++)M[i][l]=(M[i][l]+c*q[l])%P;}rank++;}printf("rank of first 666 of 670 residue rows = %d; determinant mod 251 = %d\n",rank,rank==K?det:0);}
int main(){puts("Candidate A: literal integer axes 0,1,2,3,4,5,6 and 0,1,2,3,4,5,7");run({1,2,3,4,5,6},{1,2,3,4,5,7},true);puts("Candidate B: literal integer 0,1,2,3,4,5,6 and 0,1,2,3,5,8,13");run({1,2,3,4,5,6},{1,2,3,5,8,13},true);puts("Candidate C: literal integer 0,1,2,3,4,5,6 and 0,1,2,4,8,16,32");run({1,2,3,4,5,6},{1,2,4,8,16,32},true);puts("Candidate D: reciprocal coordinates listed in proof");run({212,189,110,44,87,49},{179,98,143,44,18,1},false);}
