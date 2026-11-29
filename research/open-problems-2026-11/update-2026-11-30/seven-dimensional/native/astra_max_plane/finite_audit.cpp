// Exhaustive maximal origin-avoiding Boolean cube hyperplanes up to coordinate permutation.
// n<=6. Cramer's rule + 0/1 Hadamard bound, gcd normalization; exact ranks and weights.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
using namespace std;
ofstream cert; int n,D,a[6],fact[8],sumv[64],w[64]; uint64_t masks[16];
long long total=0,orbits=0,ones=0,frac=0,frworst=0,eq=0,pt[721]{}; vector<vector<int>> equals;
// coefficient-space rank over F_127 is exact: every 0/1 n x n minor has abs determinant <127.
bool rank_full(uint64_t mask){int row[6][6]{};bool used[6]{};int r=0;while(mask){int x=__builtin_ctzll(mask);mask&=mask-1;if(!x)continue;int v[6];for(int i=0;i<n;++i)v[i]=(x>>i)&1;for(int i=0;i<n;++i)if(v[i]){if(!used[i]){used[i]=true;copy(v,v+n,row[i]);if(++r==n)return true;break;}int u=v[i],s=row[i][i];for(int j=i+1;j<n;++j){v[j]=(s*v[j]-u*row[i][j])%127;if(v[j]<0)v[j]+=127;}v[i]=0;}}return false;}
void test(){int g=0;for(int i=0;i<n;++i)g=gcd(g,a[i]);if(!g)return;fill(masks,masks+D+1,0);for(int x=1;x<(1<<n);++x){int v=sumv[x^(x&-x)]+a[__builtin_ctz(x)];sumv[x]=v;if(v>=1&&v<=D)masks[v]|=uint64_t(1)<<x;}for(int b=1;b<=D;++b){uint64_t h=masks[b];if(gcd(b,g)>1||__builtin_popcountll(h)<n||!rank_full(h))continue;int orbit=fact[n];for(int i=0,j=0;i<n;i=j){j=i+1;while(j<n&&a[i]==a[j])++j;orbit/=fact[j-i];}if(cert.is_open()){cert<<b;for(int i=0;i<n;++i)cert<<" "<<a[i];cert<<"\n";}int wt=0;while(h){int x=__builtin_ctzll(h);h&=h-1;wt+=w[x];}assert(wt<=fact[n]);total+=orbit;++orbits;pt[wt]+=orbit;if(b>1){frac+=orbit;frworst=max<long long>(frworst,wt);assert(2*n*(fact[n]-wt)>=3*fact[n]);}if(wt==fact[n]){ones+=orbit;continue;}assert((n-1)*(fact[n]-wt)>=fact[n]);if((n-1)*(fact[n]-wt)==fact[n]){eq+=orbit;vector<int> p{b};p.insert(p.end(),a,a+n);equals.push_back(p);}}}
void gen(int j,int low){if(j==n){test();return;}for(a[j]=low;a[j]<=D;++a[j])gen(j+1,a[j]);}
int main(int argc,char** argv){if(argc!=2&&argc!=3)return 1;if(argc==3)cert.open(argv[2]);n=stoi(argv[1]);if(n<2||n>6)return 1;fact[0]=1;for(int i=1;i<=7;++i)fact[i]=i*fact[i-1];int64_t numerator=1;for(int i=0;i<=n;++i)numerator*=n+1;D=0;while(int64_t(D+1)*(D+1)*(int64_t(1)<<(2*n))<=numerator)++D;for(int x=1;x<(1<<n);++x){int k=__builtin_popcount(x);w[x]=fact[k-1]*fact[n-k];}gen(0,-D);cout<<"n="<<n<<" determinant_bound="<<D<<" total="<<total<<" coord_orbits="<<orbits<<" unit="<<ones<<" bound_equality="<<eq<<" fractional="<<frac<<" max_fractional_weight="<<frworst<<"/"<<fact[n]<<"\n";for(auto &a:equals){cout<<"  equality b="<<a[0]<<" a=";for(int i=1;i<=n;++i)cout<<' '<<a[i];cout<<'\n';}cout<<"  weight histogram, units 1/"<<fact[n]<<":";for(int i=0;i<=fact[n];++i)if(pt[i])cout<<' '<<i<<':'<<pt[i];cout<<'\n';}
