#include <iostream>
#include <array>
#include <numeric>
#include <cassert>
#include <cstdint>
using namespace std;
using B=uint32_t;using L=long long;B E[30];pair<int,int>F[30];L A[30][34];int m;
bool test(B mask){
 int n=0;array<L,34>M[30];
 // fill actual row count separately; all 26--30 source equations needed.
 n=0;for(int i=0;i<30;i++)if(!(mask>>i&1)){for(int j=0;j<m+2;j++)M[n][j]=A[i][j];++n;}
 L prev=1;int r=0;for(int k=0;k<m;k++){
  int p=r;while(p<n&&!M[p][k])++p;if(p==n)continue;
  swap(M[r],M[p]);L q=M[r][k];
  for(int i=r+1;i<n;i++){
   L c=M[i][k];for(int j=k+1;j<m+2;j++){
    __int128 z=(__int128)q*M[i][j]-(__int128)c*M[r][j];assert(z%prev==0);M[i][j]=z/prev;
   }
   M[i][k]=0;
  }
  prev=q;++r;
 }
 for(int i=r;i<n;i++)if(M[i][m]||M[i][m+1])return false;
 return true;
}

int first(B x){return __builtin_ctz(x);}
B reach(B q,int a){
 B v=1u<<a,z=0;while(v!=z){z=v;for(B r=q;r;r&=r-1){B f=E[first(r)];if(v&f)v|=f;}}return v;
}
bool pure(B q){
 for(B u=q;u;u&=u-1){int i=first(u); if(!(reach(q^(1u<<i),F[i].first)>>F[i].second&1))return false;}
 return true;
}
int main(){
 B s;cin>>s>>m;
 for(int i=0;i<30;i++){auto&[a,b]=F[i];cin>>a>>b;E[i]=1u<<a|1u<<b;}
 for(int i=0;i<30;i++)for(int j=0;j<m+2;j++)cin>>A[i][j];
 int p=0;int B0[26];for(int i=0;i<30;i++)if(!(s>>i&1))B0[p++]=i;assert(p==26);
 unsigned n=0,np=0,c=0;
 for(B q=127;q<(1u<<26);){
  B f=0;for(B u=q;u;u&=u-1)f|=1u<<B0[first(u)];
  ++n;if(pure(f)){++np;if(test(f)){++c;cout<<f<<"\n";}}
  B v=q&-q,z=q+v;q=z|(((z^q)>>2)/v);
 }
 cerr<<"true disjoint raw choices "<<n<<" pure "<<np<<" exact affine consistent "<<c<<"\n";
}
