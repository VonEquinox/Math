/* Exact signed circuits of sixteen actual height rays, not of optional
   auxiliary coordinates. Fraction-free elimination in Z[phi], raw row
   basis fixed by exact Python independence. */
#include <iostream>
#include <vector>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <climits>
using I=__int128_t;using L=long long;using U=std::uint32_t;
L conv(I t){assert(t<=LLONG_MAX&&t>=LLONG_MIN);return L(t);}
struct Q{L a=0,b=0;bool z()const{return a==0&&b==0;}};
Q sub(Q x,Q y){return{conv(I(x.a)-y.a),conv(I(x.b)-y.b)};}
Q mul(Q x,Q y){return{conv(I(x.a)*y.a+I(x.b)*y.b),conv(I(x.b)*y.a+I(x.a)*y.b+I(x.b)*y.b)};}
Q div0(Q x,Q y){assert(!y.z());Q z=mul(x,{conv(I(y.a)+y.b),-y.b});I d=I(y.a)*y.a+I(y.a)*y.b-I(y.b)*y.b;assert(d&&I(z.a)%d==0&&I(z.b)%d==0);return{conv(z.a/d),conv(z.b/d)};}
int sign(Q v){I u=2*I(v.a)+v.b,b=v.b;int s=(u>0)-(u<0),t=(b>0)-(b<0);if(!s)return t;if(!t||s==t)return s;I w=u*u-5*b*b;assert(w);return w>0?s:t;}
using V=std::vector<std::vector<Q>>;
int rrf(V &m,std::vector<int>&row,int&parity){
 int n=m.size(),c=m[0].size(),r=0;Q prev{1,0};
 for(int j=0;j<c&&r<n;j++){
  int x=r;while(x<n&&m[x][j].z())x++;if(x==n)continue;
  if(x!=r){std::swap(m[x],m[r]);std::swap(row[x],row[r]);parity=-parity;}
  auto p=m[r][j];
  for(int i=r+1;i<n;i++){
   for(int k=j+1;k<c;k++)m[i][k]=div0(sub(mul(m[i][k],p),mul(m[i][j],m[r][k])),prev);
   m[i][j]={};
  }
  prev=p;r++;
 }
 return r;
}
Q det(V m){
 int n=m.size(),p=1;std::vector<int>R(n);for(int i=0;i<n;i++)R[i]=i;
 if(rrf(m,R,p)!=n)return{};
 auto z=m.back().back();return{p*z.a,p*z.b};
}
int main(){
 Q a[6][16];for(int i=0;i<6;i++)for(int j=0;j<16;j++)std::cin>>a[i][j].a>>a[i][j].b;
 std::vector<U> mask;std::array<int,8>cnt{};
 for(int k=2;k<=7;k++)for(U m=1;m<65536;m++){
  if(__builtin_popcount(m)!=k)continue;
  bool ok=true;for(U n:mask)if((m&n)==n){ok=false;break;}
  if(!ok)continue;
  std::vector<int>C;for(int i=0;i<16;i++)if(m>>i&1)C.push_back(i);
  V v(6,std::vector<Q>(k));for(int i=0;i<6;i++)for(int j=0;j<k;j++)v[i][j]=a[i][C[j]];
  std::vector<int>R={0,1,2,3,4,5};int p=1,r=rrf(v,R,p);
  if(r==k)continue;
  assert(r==k-1);U P=0,N=0;
  for(int j=0;j<k;j++){
   V f(r);for(int i=0;i<r;i++)for(int l=0;l<k;l++)if(l!=j)f[i].push_back(a[R[i]][C[l]]);
   int d=sign(det(f))*(j%2?-1:1);assert(d);
   (d>0?P:N)|=1u<<C[j];
  }
  assert(P&&N&&(P|N)==m);
  mask.push_back(m);cnt[k]++;
  std::cout<<P<<" "<<N<<"\n";
 }
 std::cerr<<"true oriented circuit counts";for(int k=2;k<=7;k++)std::cerr<<" "<<cnt[k];std::cerr<<"\n";
}
