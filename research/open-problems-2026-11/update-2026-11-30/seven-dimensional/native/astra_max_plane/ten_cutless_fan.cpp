// From integral orbit columns, verify ALL auxiliary cone inequalities directly and exhaust integer choices.
// No reliance on correctness/completeness of the supplied fan, which merely accelerates this search.
#include<bits/stdc++.h>
using namespace std;using Z=long long;using V=array<Z,5>;Z D(V a,V b){Z t=0;for(int j=0;j<5;j++)t+=a[j]*b[j];return t;}
int n;V Y;vector<V>A;vector<vector<V>>F;Z den;array<V,5>iv;long long calls;vector<int>x,ans;
bool rec(int i,V r){calls++;if(i==n-5){for(int j=0;j<5;j++){Z v=D(iv[j],r);if(v<0||v%den)return false;x[n-5+j]=v/den;}ans=x;return true;}
 Z lo=0,hi=1LL<<30;for(int j=0;j<5;j++)if(A[i][j])hi=min(hi,r[j]/A[i][j]);for(auto f:F[i+1]){Z t=D(f,A[i]),v=D(f,r);if(!t){if(v<0)return false;}else if(t>0){if(v<0)return false;hi=min(hi,v/t);}else if(v<0)lo=max(lo,(-v-t-1)/-t);}
 for(Z z=lo;z<=hi;z++){x[i]=z;V s=r;for(int j=0;j<5;j++)s[j]-=z*A[i][j];if(rec(i+1,s))return true;}return false;}
int main(int ac,char**av){cin>>n;for(auto&v:Y)cin>>v;A.resize(n);F.resize(n-4);x.resize(n);for(auto&a:A)for(auto&v:a)cin>>v;for(int i=0;i<=n-5;i++){int z;cin>>z;F[i].resize(z);for(auto&f:F[i]){for(auto&v:f)cin>>v;for(int j=i;j<n;j++)assert(D(f,A[j])>=0);}}cin>>den;for(int i=0;i<5;i++){for(auto&x:iv[i])cin>>x;for(int j=0;j<5;j++)assert(D(iv[i],A[n-5+j])==(i==j?den:0));}for(int a=1;a<ac;a++){int q=atoi(av[a]);V r=Y;for(auto&z:r)z*=q;calls=0;bool yes=rec(0,r);cout<<q<<" "<<yes<<" depth-nodes "<<calls;if(yes){V t{};for(int i=0;i<n;i++)for(int j=0;j<5;j++)t[j]+=ans[i]*A[i][j];assert(t==r);for(auto x:ans)cout<<" "<<x;}cout<<endl;}}
