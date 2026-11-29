#include <iostream>
#include <array>
#include <numeric>
#include <cassert>
#include <cstdint>
using namespace std;
using B=uint32_t;using L=long long;L A[30][34];int m;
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
int main(int argc,char**argv){
 cin>>m;assert(0<=m&&m<=32);for(int i=0;i<30;i++)for(int j=0;j<m+2;j++)cin>>A[i][j];
 for(int k=argc>1?stoi(argv[1]):4;k<=(argc>2?stoi(argv[2]):4);k++){
  long long n=0,c=0;assert(k>0&&k<30);B all=1u<<30;
  for(B q=(1u<<k)-1;q<all;){
   ++n;if(test(q)){if(c<8)cout<<"feasible affine support upper mask "<<q<<"\n";++c;}
   B v=q&(-q),z=q+v;q=z|(((z^q)>>2)/v);
  }
  cerr<<"Q(phi) real-unrestricted c+A z with at most "<<k<<" potentially nonzero rows; "<<n<<" patterns; affine consistent "<<c<<"\n";
  if(c)break;
 }
}
