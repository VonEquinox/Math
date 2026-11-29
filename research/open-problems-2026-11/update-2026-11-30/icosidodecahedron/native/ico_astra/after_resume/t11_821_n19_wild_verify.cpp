#include <array>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
using namespace std;using B=uint32_t;using U=uint64_t;
struct X{B m,z;array<B,4>c;};
vector<X> A;vector<int>S,P;vector<B>pairs;
int t[7];
B mate(B p){for(B q:pairs)if(p&q)return q;assert(false);return 0;}
bool valid(B a,B b,B c,B d){
 B x=A[a].m|A[d].m,y=A[b].m|A[c].m;
 B p=x&~y,q=y&~x;
 for(B t=p;t;t&=t-1)if((mate(t&(-t))&x)!=mate(t&(-t)))return false;
 for(B t=q;t;t&=t-1)if((mate(t&(-t))&y)!=mate(t&(-t)))return false;
 if(p){bool ok=false;for(B l:pairs)if((l&y)==l)ok=true;if(!ok)return false;}
 if(q){bool ok=false;for(B l:pairs)if((l&x)==l)ok=true;if(!ok)return false;}
 return true;
}
U S0=0,S1=0,L=0,f=0,W=0;
void assess(int n){
 ++S1;
 array<int,7> Z;copy(t,t+n,Z.begin());sort(Z.begin(),Z.end());
 do{
  if(Z[0]>Z[1]||Z[1]>Z[2])continue;
  B u=A[Z[0]].z&A[Z[1]].z&A[Z[2]].z&A[Z[3]].z;
  B v=A[Z[4]].z&A[Z[5]].z&A[Z[6]].z;
  bool w=true;
  for(int i=0;i<3;i++){
   B c=A[Z[i]].z&A[Z[i+4]].z;
   if((u|c)!=A[Z[i]].z||(v|c)!=A[Z[i+4]].z){w=false;break;}
  }
  if(!w)continue;
  ++L;
  for(int i=0;i<3&&w;i++)for(int j=i+1;j<3;j++)if(!valid(Z[i],Z[i+4],Z[j],Z[j+4])){w=false;break;}
  if(w)++W;
 }while(next_permutation(Z.begin(),Z.end()));
}
void walk(int k,int st,int n,array<B,4>a){
 if(k==n){
  ++S0;
  B f=a[0]&a[1]&a[2]&a[3];
  if(n==7){
   // A score of nine needs all seven sharing and was globally excluded
   // by the earlier wildcard capacity theorem. Include it anyway here.
   if(__builtin_popcount(f)>=8)assess(7);
  }else{
   if(__builtin_popcount(f)!=7)return;
   for(int q:P){
    auto b=A[q];B M=~B(0);for(int i=0;i<4;i++)M&=a[i]|b.c[i];
    if(__builtin_popcount(M)>=8){t[6]=q;assess(7);}
   }
  }
  return;
 }
 for(int i=st;i<=int(S.size())-n+k;i++){
  t[k]=S[i];auto b=a;
  for(int j=0;j<4;j++)b[j]|=A[t[k]].c[j];
  walk(k+1,i+1,n,b);
 }
}
int main(){
 int n,m;cin>>n>>m;for(int i=0,x;i<60;i++)cin>>x;A.resize(n);
 vector<int> sh(n);
 for(int i=0;i<n;i++){cin>>A[i].m>>A[i].z;for(auto &x:A[i].c)cin>>x;cin>>sh[i];}
 for(int i=0;i<m;i++){B a,b;cin>>a>>b;pairs.push_back(a);pairs.push_back(b);}
 sort(pairs.begin(),pairs.end());pairs.erase(unique(pairs.begin(),pairs.end()),pairs.end());
 assert(pairs.size()==6);B I=0;for(B q:pairs){assert(!(I&q));I|=q;};
 assert(I==4095);
 for(int i=0,x;i<n;i++){cin>>x;if(x)(sh[i]?S:P).push_back(i);}
 walk(0,0,6,{});walk(0,0,7,{});
 cout<<"independent partial wildcard sums from antipodal pairs raw sets "<<S0<<" capacity suitable "<<S1<<" coherent raw layouts "<<L<<" exact equal sums "<<W<<"\n";
 assert(W==0);
}
