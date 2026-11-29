// Exact exhaustive three-plane search for four-row swap target; raw coordinates, no unit assumption.
// Affine ranks via a prime larger than Hadamard bound for all 8x8 0-1 minors (4096).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std; using U=unsigned __int128;
int n,d,lim,P=65521,invp[65521]; U D,O,V; int bits(U z){return __builtin_popcountll((uint64_t)z)+__builtin_popcountll((uint64_t)(z>>64));}
int first(U z){return uint64_t(z)?__builtin_ctzll((uint64_t)z):64+__builtin_ctzll((uint64_t)(z>>64));}
struct Basis{
 array<array<int,8>,8>a{}; int rk=0;
 bool add(int s){
   array<int,8>b{}; for(int j=0;j<n;j++)b[j]=(s>>j)&1;b[n]=1;
   for(int i=0;i<d;i++)if(a[i][i]&&b[i]){int u=b[i];for(int j=0;j<d;j++)b[j]=(b[j]+P-(int64_t(u)*a[i][j])%P)%P;}
   int i=0;while(i<d&&!b[i])i++;if(i==d)return false;int f=invp[b[i]];
   for(int j=0;j<d;j++)b[j]=int64_t(b[j])*f%P;
   for(int k=0;k<d;k++)if(a[k][k]&&a[k][i]){int u=a[k][i];for(int j=0;j<d;j++)a[k][j]=(a[k][j]+P-int64_t(u)*b[j]%P)%P;}
   a[i]=b;rk++;return true;
 }
 U close()const{
   U res=(lim==128?U(-1):(U(1)<<lim)-1);int tab[128],c[8];
   for(int k=0;k<d;k++)if(!a[k][k]){for(int j=0;j<d;j++)c[j]= j==k?1:P-a[j][k];
     tab[0]=c[n];for(int s=1;s<lim;s++)tab[s]=tab[s&(s-1)]+c[__builtin_ctz(s)];
     U ok=0;for(int s=0;s<lim;s++)if(tab[s]%P==0)ok|=U(1)<<s;
     res&=ok;}
   return res;
 }
};
set<U> legal,seen;long long seeds,tests;int want;
void walk(Basis const&B,U m){
 if(!seen.insert(m).second)return;
 if(m&~V)return;legal.insert(m);if(B.rk==n)return;
 for(U z=V&~m;z;z&=z-1){int i=first(z);Basis b=B;bool ok=b.add(i);assert(ok);walk(b,b.close());}
}
void seed(U z,int j,Basis b){
 if(j==0){seeds++;walk(b,b.close());return;} if(bits(z)<j)return;
 int s=first(z);z&=z-1;seed(z,j,b);b.add(s);seed(z,j-1,b);
}
map<U,bool> exact;bool one(U g){
 auto it=exact.find(g);if(it!=exact.end())return it->second;Basis b;for(U z=g;z;z&=z-1)b.add(first(z));return exact[g]=b.close()==g;
}
void dump(U m){cout<<" [";for(U z=m;z;z&=z-1)cout<<first(z)<<",";cout<<"]";}
int main(int argc,char**argv){invp[1]=1;for(int i=2;i<P;i++)invp[i]=P-int64_t(P/i)*invp[P%i]%P;
 for(int k=1;k<argc;k++){int r=atoi(argv[k]);n=3+2*r;d=n+1;lim=1<<n;assert(n<=7);
 O=D=0;for(int s=0;s<lim;s++){
  int h=0;for(int i=0;i<2;i++)for(int j=0;j<2;j++){int q=__builtin_popcount(unsigned(s))-(r+1)*(((s>>i)&1)+((s>>(2+j))&1));h+=q==1;}
  assert(!(h&1));if(h==2)O|=U(1)<<s;if(h==4)D|=U(1)<<s;
 }V=O|D;legal.clear();seen.clear();seeds=tests=0;exact.clear();want=(bits(D)+1)/2;seed(D,want,{});
 bool yes=false;long long pairs=0;for(auto it=legal.begin();it!=legal.end()&&!yes;it++)for(auto jt=it;jt!=legal.end()&&!yes;jt++){pairs++;
 U a=*it,b=*jt;if((a&b&O)||(D&~(a|b)))continue;U c=(O&~(a|b))|(D&(a^b));tests++;
 if(one(c)){yes=true;cout<<"genuine ";dump(a);dump(b);dump(c);cout<<endl;}}
 cout<<"r "<<r<<" n "<<n<<" singles "<<bits(O)<<" doubles "<<bits(D)<<" minimum D two rows "<<want<<" seedsets "<<seeds<<" native flats visited "<<seen.size()<<" legal high-D traces "<<legal.size()<<" high-D pairs tested "<<pairs<<" possible residual pairs "<<tests<<" distinct exact third "<<exact.size()<<" three real "<<yes<<endl;
 }}
