// All complete maximal proper hyperplane sections of O_3 x cube_3 (48 marked points), modulo signed permutations independently on both 3-coordinates. No graph or price data.
#include <array>
#include <set>
#include <vector>
#include <numeric>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <cassert>
using namespace std;using V=array<int,7>;using B=array<V,7>;vector<V> X;set<V>P;long long bases=0;
bool add(B&b,V v){for(int j=0;j<7;j++)if(v[j]){if(!b[j][j]){if(v[j]<0)for(int&k:v)k=-k;b[j]=v;return true;}int a=b[j][j],c=v[j],u=0;for(int i=j;i<7;i++){v[i]=a*v[i]-c*b[j][i];u=gcd(u,abs(v[i]));}if(u)for(int i=j;i<7;i++)v[i]/=u;}return false;}
void go(B b,int at,int k){if(k==6){bases++;V n{};for(int i=6;i>=0;i--){if(!b[i][i]){n[i]=1;continue;}int c=0;for(int j=i+1;j<7;j++)c+=b[i][j]*n[j];int h=gcd(abs(c),b[i][i]);for(int j=i+1;j<7;j++)n[j]*=b[i][i]/h;n[i]=-c/h;}int d=0;for(int&i:n)d=gcd(d,i=abs(i));for(int&i:n)i/=d;sort(n.begin()+1,n.begin()+4);sort(n.begin()+4,n.end());P.insert(n);return;}
 for(int j=at;j+6-k<=48;j++){B w=b;if(add(w,X[j]))go(w,j+1,k+1);}}
int main(){for(int j=0;j<3;j++)for(int h:{1,-1})for(int x=0;x<8;x++){V v{};v[0]=1;v[j+1]=h;for(int i=0;i<3;i++)v[4+i]=x>>i&1?1:-1;X.push_back(v);}B b{};assert(add(b,X[0]));go(b,1,1);for(V n:P){for(int i:n)cout<<i<<" ";cout<<"\n";}cerr<<bases<<" anchored rank6 bases -> "<<P.size()<<" section orbits"<<endl;}
