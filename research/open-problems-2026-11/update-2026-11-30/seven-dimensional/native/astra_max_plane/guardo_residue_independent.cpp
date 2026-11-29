/* Independent exact public-checkable residue matrix for a split projective grid: native integer Lagrange residue plus an Euler differential recurrence; does NOT compute a compositional inverse or use FFT/block floating arithmetic. Input a m prime (251 or 127), followed by 2(a-1) coefficient pairs. */
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <cstdint>
using namespace std;using V=vector<int>;using P=vector<V>;
template<int mod>int canon(long long n){int t=n%mod;return t<0?t+mod:t;}
template<int mod> void go(int a,int m){int R=2*a-1;auto zero=[&](){return P(R,V(R));};auto one=zero();one[0][0]=1;auto product=[&](const P&f,const P&g){P c=zero();for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)if(f[i][j])for(int k=0;k<R-i;k++)for(int t=0;t<R-i-j-k;t++)if(g[k][t])c[i+k][j+t]=(c[i+k][j+t]+f[i][j]*g[k][t])%mod;return c;};auto euler=[&](P A){for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)A[i][j]=A[i][j]*(i+j)%mod;return A;};P U=one,Vv=one;
for(int i=0;i<2*(a-1);i++){int c,d;scanf("%d%d",&c,&d);P L=one;L[1][0]=c%mod;L[0][1]=d%mod;if(i<a-1)U=product(U,L);else Vv=product(Vv,L);}
auto der=[&](P L,int i,int j){P K=zero();for(int x=i;x<R;x++)for(int y=j;y<R-x;y++)K[x-i][y-j]=L[x][y]*(i?x:y)%mod;return K;};auto mon=[&](P L,int i,int j){P K=zero();for(int x=0;x<R-i;x++)for(int y=0;y<R-i-j-x;y++)K[x+i][y+j]=L[x][y];return K;};auto plus=[&](P A,P B,int s){for(int i=0;i<R;i++)for(int j=0;j<R-i;j++)A[i][j]=canon<mod>(A[i][j]+s*B[i][j]);return A;};
P D=product(U,Vv),A=product(euler(U),Vv),B=product(U,euler(Vv));P J=plus(product(plus(U,mon(der(U,1,0),1,0),1),plus(Vv,mon(der(Vv,0,1),0,1),1)),mon(product(der(U,0,1),der(Vv,1,0)),1,1),-1);
int inv[mod];inv[1]=1;for(int i=2;i<mod;i++)inv[i]=mod-mod/i*inv[mod%i]%mod;vector<pair<int,int>> beta;for(int u=0;u<a-1;u++)for(int v=0;u+v<a-1;v++)if(u+v)beta.push_back({u,v});int h=m-1,n=m*(m-1)/2;vector<vector<unsigned char>> M;auto Rids=vector<vector<int>>(beta.size(),V(h+1,-1));for(int t=0;t<(int)beta.size();t++)for(int I=beta[t].first;I<=h-beta[t].second;I++){Rids[t][I]=M.size();M.emplace_back(n,0);}
for(int ni=0;ni<=h;ni++)for(int nj=0;nj+ni<=h;nj++) {P v(ni+1,V(nj+1));v[0][0]=1;
for(int i=0;i<=ni;i++)for(int j=0;j<=nj;j++)if(i+j){long long z=0;for(int e=0;e<=min(i,R-1);e++)for(int f=0;f<=min(j,R-1-e);f++)if(e+f)z+=(long long)(-(ni+1)*A[e][f]-(nj+1)*B[e][f]-(i+j-e-f)*D[e][f])*v[i-e][j-f];v[i][j]=canon<mod>(z)*inv[i+j]%mod;}
for(int t=0;t<(int)beta.size();t++){auto [u,w]=beta[t];int i=ni-u,j=nj-w;if(i<0||j<0)continue;long long z=0;for(int e=0;e<=min(i,R-1);e++)for(int f=0;f<=min(j,R-1-e);f++)z+=J[e][f]*v[i-e][j-f];int k=z%mod;if(!k)continue;int s=h-ni-nj;if(s<0||s>=h)continue;for(int ii=0;ii<=s;ii++){int id=Rids[t][ii+ni];if(id>=0)M[id][s*(s+1)/2+ii]=k;}}
}
int nr=M.size();printf("a=%d m=%d prime=%d rows=%d cols=%d; ",a,m,mod,nr,n);fflush(stdout);V perm(nr);for(int i=0;i<nr;i++)perm[i]=i;int rank=0,det=1,swaps=0;for(int c=0;c<n &&rank<nr;c++){int at=rank;while(at<nr&&!M[at][c])at++;if(at==nr)continue;if(at!=rank){swap(M[at],M[rank]);swap(perm[at],perm[rank]);swaps++;}int pivot=M[rank][c];det=det*pivot%mod;auto &lead=M[rank];for(int i=rank+1;i<nr;i++)if(M[i][c]) {int mult=(mod-M[i][c])*inv[pivot]%mod;auto &row=M[i];for(int j=c;j<n;j++)row[j]=(row[j]+mult*lead[j])%mod;}rank++;}
// Permutation of ALL rows has 'swaps' inversions modulo 2; report determinant for pivot rows IN THE SELECTED PIVOT ORDER (no sign correction needed in that order, since previous eliminations on candidates are row additions). Re-evaluate filtered rows in precisely that order to reproduce the product.
printf("native rank=%d, pivot-product=%d, swaps=%d",rank,det,swaps);if(rank==n && nr-n<=40){printf("; unused original rows (zero-based):");sort(perm.begin()+rank,perm.end());for(int i=rank;i<nr;i++)printf(" %d",perm[i]);}puts("");}
int main(){int a,m,p; if(scanf("%d%d%d",&a,&m,&p)!=3)return 2;if(p==251)go<251>(a,m);else if(p==127)go<127>(a,m);else return 3; return 0;}
