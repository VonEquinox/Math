#include <cstdint>
#include <array>
#include <vector>
#include <iostream>
#include <map>
#include <algorithm>
using namespace std;
using V=array<int,3>;
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int det(V a,V b,V c){return dot(cross(a,b),c);}
bool zero(V v){return !v[0]&&!v[1]&&!v[2];}
int val(V a,int i){return i==3?-a[0]-a[1]-a[2]:a[i];}
int pos(V a){int z=0;for(int i=0;i<4;i++)if(!val(a,i))z|=1<<i;return z;}
V neg(V a){for(auto &x:a)x=-x;return a;}
bool same(initializer_list<int> vs){auto a=*vs.begin();for(int x:vs)if(!x||(x>0)!=(a>0))return false;return true;}
vector<V> roots, X;
uint64_t cnt[7];
int largest=0,CAP[32][32],NR,T;
map<int,uint64_t>D;
vector<vector<V>> freecs;
void eval(vector<V> const& L,array<int,4> w,int trip){
 for(auto v:L){int z=pos(v);for(int i=0;i<4;i++)w[i]+=z>>i&1;}
 if(w[0]!=5||*min_element(w.begin()+1,w.end())<3||*max_element(w.begin()+1,w.end())>5)return;
 if(count(w.begin()+1,w.end(),3)>1)return;
 if(w[1]==3||w[2]==3||w[3]==3){
   if(trip<0)return;
   int z=pos(roots[trip]); bool good=false;
   for(int j=1;j<4;j++)if(w[j]==3&&(z>>j&1))
      for(int k=1;k<4;k++)if(k!=j&&w[k]==5&&(z>>k&1))good=true;
   if(!good)return;
 }
 ++cnt[0]; for(V a:L)X.push_back(a);
 auto clean=[&](){for(size_t i=0;i<L.size();i++)X.pop_back();};
 array<int,10> h;for(int i=0;i<10;i++)h[i]=pos(X[i]);
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
   V c=cross(X[i],X[j]);if(zero(c))continue;
   int p=0,q=0,z=0;for(auto e:X){int d=dot(e,c);p+=d>0;q+=d<0;z+=d==0;}
   if(min(p,q)<2||z>5){clean();return;}
 }
 ++cnt[1];
 vector<int>S;int N=0;array<int,4> shortN{};
 auto addshort=[&](int q){N++;S.push_back(q);for(int i=0;i<4;i++)shortN[i]+=q>>i&1;};
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
  V a=X[i],b=X[j];auto c=cross(a,b);
  if(zero(c)){if(dot(a,b)<0)addshort(h[i]&h[j]);continue;}
  for(int k=j+1;k<10;k++){
   V d=X[k];
   if(dot(c,d))continue;
   for(V e: roots)if(dot(c,e)){
    if(same({det(b,d,e),-det(a,d,e),dot(c,e)}))addshort(h[i]&h[j]&h[k]);
    break;
   }
  }
 }
 if(shortN[0]<4||*min_element(shortN.begin()+1,shortN.end())<2){clean();return;}
 ++cnt[2];
 for(int i=1;i<4;i++)for(int j=i+1;j<4;j++){
  int mask=(1<<i)|(1<<j);
  if(count_if(S.begin(),S.end(),[&](int q){return q&mask;})<=3){clean();return;}
 }
 ++cnt[3];
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int k=j+1;k<10;k++)for(int m=k+1;m<10;m++){
   auto a=X[i],b=X[j],c=X[k],d=X[m];
   if(same({det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c)}))N++;
 }
 largest=max(largest,N);
 if(N<19){clean();return;}
 ++cnt[4];
 for(int f=1;f<16;f++){
  int m=1+count_if(S.begin(),S.end(),[&](int q){return q&f;});
  int need=2*__builtin_popcount(unsigned(f))+3*(f&1);
  if(CAP[min(N+1,31)][min(m,31)]<need){clean();return;}
 }
 ++cnt[5];D[N]++;
 cout<<"C "<<T<<" "<<N;
 for(auto a:shortN)cout<<" "<<a;
 for(auto a:X)for(int v:a)cout<<" "<<v;
 cout<<"\n";
 clean();
}
void gen(int i,int n,array<int,4>w,int trip=-1){
 if(i==6){if(n==NR)for(auto const& L:freecs)eval(L,w,trip);return;}
 for(int z=0;z<=3;z++){
  if(n+z>NR||n+z+3*(5-i)<NR||(z==3&&trip!=-1))continue;
  auto W=w;int h=pos(roots[i]);
  for(int j=0;j<4;j++)W[j]+=z*(h>>j&1);
  if(*max_element(W.begin(),W.end())>5)continue;
  for(int p=0;p<=z;p++){
   for(int j=0;j<p;j++)X.push_back(roots[i]);
   for(int j=p;j<z;j++)X.push_back(neg(roots[i]));
   gen(i+1,n+z,W,(z==3)?i:trip);
   for(int j=0;j<z;j++)X.pop_back();
  }
 }
}
int main(){
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){V z{};if(i<3)z[i]=1;if(j<3)z[j]=-1;roots.push_back(z);}
 for(auto &row: CAP)for(auto &x:row)cin>>x;
 int m;
 while(cin>>T>>NR>>m){
  freecs.assign(m,vector<V>(10-NR));
  for(auto& L:freecs)for(auto &a:L)for(auto &x:a)cin>>x;
  for(auto &x:cnt)x=0;largest=0;D.clear();gen(0,0,{});
  cerr<<"layer "<<T<<" roots "<<NR<<" comps "<<m<<" filters";
  for(int i=0;i<6;i++)cerr<<" "<<cnt[i];
  cerr<<" max N "<<largest<<" N retained";for(auto [n,c]:D)cerr<<" "<<n<<":"<<c;cerr<<"\n";
 }
}
