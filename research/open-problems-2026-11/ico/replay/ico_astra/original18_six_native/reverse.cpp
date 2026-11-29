#include<bits/stdc++.h>
using namespace std;using U=uint64_t;int p,q,e;using V=vector<int>;int pc(int x){return __builtin_popcount(x);}U code(V a){sort(a.begin(),a.end());U t=0;for(int x:a)t=(t<<p)|x;return t;}V vec(U t){V a(q);for(int i=q-1;i>=0;i--){a[i]=t&((1<<p)-1);t>>=p;}return a;}
U canon(V a){V d(p);for(int z:a)for(int i=0;i<p;i++)d[i]+=z>>i&1;V ds=d;sort(ds.rbegin(),ds.rend());V t(p);iota(t.begin(),t.end(),0);U best=UINT64_MAX;do{bool ok=1;for(int i=0;i<p;i++)if(d[t[i]]!=ds[i])ok=0;if(!ok)continue;V c;for(int z:a){int k=0;for(int i=0;i<p;i++)k|=(z>>t[i]&1)<<i;c.push_back(k);}best=min(best,code(c));}while(next_permutation(t.begin(),t.end()));return best;}
bool profile(const V& rows,int ncol){
 int n=rows.size();const int C[13]={0,0,1,2,4,6,9,12,16,18,20,22,24};
 for(int a=1;a<(1<<n);a++){int p=__builtin_popcount(a),deg[10]{};for(int i=0;i<n;i++)if(a>>i&1)for(int j=0;j<ncol;j++)deg[j]+=(rows[i]>>j)&1;sort(deg,deg+ncol,greater<int>());int e=0;for(int j=0;j<ncol;j++){e+=deg[j];if(e>C[p+j+1])return false;}}return true;}

bool ok5(V a,int b){for(int mask=0;mask<(1<<b);mask++)if(pc(mask)==5){int k=0,fr=0;for(int x:a){int l=mask&~x;if(!l)k++;else if(!(l&(l-1)))fr|=l;}if(k>=3||k==2&&pc(fr)>=2)return false;}return true;}
int main(int n,char**v){assert(n==4);int z=atoi(v[1]);p=atoi(v[2]);q=18-z-p;e=30-z;int h=p*q-e;set<U>s{0};
 for(int k=0;k<h;k++){set<U>x;for(auto t:s){auto a=vec(t);for(int j=0;j<q;j++){if(j&&a[j]==a[j-1])continue;for(int i=0;i<p;i++)if(!(a[j]>>i&1)){a[j]^=1<<i;x.insert(canon(a));a[j]^=1<<i;}}}s=move(x);}
 set<U>keep;for(auto t:s){V a=vec(t),r(p);for(auto&x:a)x^=(1<<p)-1;for(int i=0;i<p;i++)for(int j=0;j<q;j++)r[i]|=(a[j]>>i&1)<<j;if(ok5(r,q)&&ok5(a,p)&&profile(a,p))keep.insert(t);}ifstream f(v[3]);int pp,qq;set<U>exp;while(f>>pp>>qq){assert(pp==p&&qq==q);V a(q);for(int&x:a)f>>x,x^=(1<<p)-1;exp.insert(canon(a));}assert(exp==keep);cout<<"PASS reverse orbit-by-orbit single-entry deletion z,p,q "<<z<<" "<<p<<" "<<q<<" all incidence orbits "<<s.size()<<" physical survivor sets identical "<<keep.size()<<endl;}
