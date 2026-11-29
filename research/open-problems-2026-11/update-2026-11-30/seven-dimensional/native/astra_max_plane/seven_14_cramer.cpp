// Independent 7D near-facet audit directly over sorted EIGHT augmented coefficients,
// with only Hadamard (14 and 32), no rank databases, seven_orbits file, search solver, or floating point.
#include <array>
#include <numeric>
#include <map>
#include <set>
#include <vector>
#include <cassert>
#include <algorithm>
#include <cstdlib>
#include <iostream>
using namespace std;using T=array<int,4>;using K=array<int,9>;int a[8],sums[128],lay[128],cw[128];long long tested=0;map<T,set<K>> types;
bool rank7(int *hit,int z){int E[7][7]{};int mask=0;for(int h=0;h<z;h++){int c[7]{};for(int j=0;j<7;j++)c[j]=(hit[h]>>j)&1;for(int j=0;j<7;j++){if(!c[j])continue;if(!(mask>>j&1)){copy(c,c+7,E[j]);mask|=1<<j;break;}int f=c[j],g=E[j][j];for(int l=j+1;l<7;l++)c[l]=(g*c[l]-f*E[j][l]+127*127)%127;c[j]=0;}if(mask==127)return true;}return false;}
void leaf(int sum){if(sum<2||sum>64||(sum&1))return;int d=sum/2,g=d;for(int x:a)g=gcd(g,abs(x));if(g!=1)return;if(a[0]==0&&a[5]==0&&a[6]==1&&a[7]==1)return;
 int W=0,z=0,pts[128];T sig{};tested++;
 for(int x=1;x<128;x++){const int f=x&-x;int y=sums[x^f]+a[__builtin_ctz(f)];sums[x]=y;if(y==d){pts[z++]=x;W+=cw[x];sig[lay[x]]++;}}
 if(W<6485||!rank7(pts,z))return;
 assert(W<=8820);K p{d};copy(a,a+8,p.begin()+1);types[sig].insert(p);
}
void rec(int i,int lo,int sum){if(i==8){leaf(sum);return;}for(int j=lo;j<=14;j++){if(sum+j*(8-i)>64)break;if(sum+j+14*(7-i)<2)continue;a[i]=j;rec(i+1,j,sum+j);}}
int main(){int w[]{660,5,184,243};for(int s=1;s<128;s++){int k=__builtin_popcount(s);lay[s]=min(k,8-k)-1;cw[s]=w[lay[s]];}rec(0,-14,0);long long z=0;for(auto const&[T,V]:types){for(auto x:V){for(int v:T)cout<<v<<" ";for(int v:x)cout<<v<<" ";cout<<"\n";z++;}}cerr<<"sorted primitive candidates "<<tested<<"; near type signatures "<<types.size()<<"; near S8 orbits "<<z<<"\n";assert(types.size()==12);}
