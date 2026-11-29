/* Integer-only independent reconstruction for general (not required split) curves
   of Guardo--Van Tuyl 2.5(2). Every homogeneous bivariate inverse coefficient
   is reconstructed by evaluating (s,t)=(z,lambda*z) for lambda=0,...,h and
   ordinary degree-by-degree 1D power series arithmetic, then interpolation.
   Input a m p followed by paired integer coefficients in total-degree order
   2<=n<=a; inside n use x-exponent 0,...,n. Unit Jacobian at the origin. */
#include <cstdio>
#include <vector>
#include <algorithm>
#include <utility>
#include <cassert>
using namespace std;
int main(){int a,m,p;if(scanf("%d%d%d",&a,&m,&p)!=3)return 2;int h=m-1;if(p!=251||h>=p)return 2;
using V=vector<int>;using M=vector<V>;auto mod=[&](long long z){z%=p;return int(z<0?z+p:z);};
int inv[251]={};inv[1]=1;for(int k=2;k<p;k++)inv[k]=p-(p/k*inv[p%k])%p;
vector<pair<int,int>> ex;M id(a+1,V(a+1,-1));V f,g;
for(int d=0;d<=a;d++)for(int u=0;u<=d;u++){int v=d-u;id[u][v]=ex.size();ex.emplace_back(u,v);int A=0,B=0;if(d>=2)assert(scanf("%d%d",&A,&B)==2);f.push_back(A);g.push_back(B);}
int count=ex.size(),K=id[a-2][0]+1,n=m*(m-1)/2;vector<M> vals(K,M(m,V(m)));
for(int l=0;l<=h;l++){M q(count,V(m));q[0][0]=1;
for(int d=1;d<=h;d++){
 long long fx=0,gy=0;for(int t=3;t<count;t++){auto [u,v]=ex[t];int j=u?id[u-1][v]:id[u][v-1],b=u?id[1][0]:id[0][1];long long z=0;
 for(int i=1;i<d;i++)z+=q[j][i]*q[b][d-i];q[t][d]=mod(z);fx+=(long long)f[t]*q[t][d];gy+=(long long)g[t]*q[t][d];}
 q[id[1][0]][d]=mod((d==1)-fx);q[id[0][1]][d]=mod((d==1?l:0)-gy);
}
for(int t=1;t<K;t++)for(int d=1;d<=h;d++)vals[t][d][l]=q[t][d];
}
// Precompute binomial(lambda,k), as polynomials in lambda.
M bases(m,V(m));bases[0][0]=1;
for(int k=1;k<=h;k++)for(int j=0;j<=k;j++)bases[k][j]=mod((j?bases[k-1][j-1]:0)-(k-1)*bases[k-1][j])*inv[k]%p;
for(int t=1;t<K;t++)for(int d=1;d<=h;d++){V z=vals[t][d],co(m);
for(int k=0;k<=d;k++){for(int j=0;j<=k;j++)co[j]=(co[j]+z[0]*bases[k][j])%p;
 for(int j=0;j<d-k;j++)z[j]=mod(z[j+1]-z[j]);}vals[t][d]=co;}
// For all monomials H of degree 1..a-2 and all (i,j) with i+j=h.
vector<vector<unsigned char>> A((K-1)*m,vector<unsigned char>(n));
for(int t=1;t<K;t++)for(int I=0;I<=h;I++){auto &v=A[(t-1)*m+I];int J=h-I;
 for(int e=0;e<h;e++)for(int i=max(0,e-J);i<=min(e,I);i++){int j=e-i;v[e*(e+1)/2+i]=vals[t][h-e][J-j];}}
int rows=A.size();printf("a=%d m=%d dimension=%d x %d; ",a,m,rows,n);fflush(stdout);int rank=0,det=1;
for(int c=0;c<n&&rank<rows;c++){int k=rank;while(k<rows&&!A[k][c])k++;if(k==rows)continue;if(k!=rank){swap(A[k],A[rank]);det=mod(-det);}auto&lead=A[rank];int piv=lead[c];det=det*piv%p;for(int i=rank+1;i<rows;i++)if(A[i][c]){auto &row=A[i];int mul=(p-row[c])*inv[piv]%p;for(int j=c;j<n;j++)row[j]=(row[j]+mul*lead[j])%251;}rank++;}
printf("native exact rank=%d, signed square det=%d mod %d\n",rank,det,p);return rank==n?0:1;}
