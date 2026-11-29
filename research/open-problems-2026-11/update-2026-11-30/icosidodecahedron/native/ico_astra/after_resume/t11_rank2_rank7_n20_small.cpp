#include "t11_active_exact.hpp"
#include <array>
#include <climits>
#include <set>
using namespace std;
using V=array<long long,34>;
int main(){
 setup();int N;cin>>N;long long n=0,back=0;
 for(int h=0;h<N;h++){
  B R;cin>>R;long long c[30][2];for(auto &r:c)cin>>r[0]>>r[1];int id[4];for(int&a:id)cin>>a;int m;cin>>m;set<B>kept;
  int D[32],nb=0;for(B u=R;u;u&=u-1)D[nb++]=__builtin_ctz(u);
  for(int s=0;s<m;s++){
   B F;cin>>F;++n;V M[30]={};int t=0,e=0;auto add=[&](int j){for(int i=0;i<nb;i++)M[t][i]=AA[j][D[i]];M[t][nb]=c[j][0];M[t++][nb+1]=c[j][1];};
   for(int j=0;j<30;j++)if(!(F>>j&1))add(j);e=t;for(int j=0;j<30;j++)if(F>>j&1)add(j);
   long long p=1;int r=0;for(int k=0;k<nb&&r<e;k++){
    int l=r;while(l<e&&!M[l][k])++l;if(l==e)continue;if(l!=r)swap(M[l],M[r]);auto q=M[r][k];
    for(int j=r+1;j<30;j++){auto a=M[j][k];for(int i=k+1;i<nb+2;i++)M[j][i]=val((__int128_t)q*M[j][i]-(__int128_t)a*M[r][i],p);M[j][k]=0;}
    p=q;++r;
   }
   bool a=true;
   for(int j=r;j<e;j++)if(M[j][nb]||M[j][nb+1]){a=false;break;}
   if(!a)continue;
   for(int j=e;j<30;j++)if(none_of(M[j].begin(),M[j].begin()+nb+2,[](long long s){return s!=0;})){a=false;break;}
   if(!a)continue;
   ++back;kept.insert(F);cout<<id[0]<<" "<<id[1]<<" "<<id[2]<<" "<<id[3]<<" "<<F<<"\n";
  }
  cerr<<"actual 2x2 "<<id[0]<<" "<<id[1]<<" "<<id[2]<<" "<<id[3]<<" feasible small-axis signs "<<kept.size()<<"/"<<m<<"\n";
 }
 cerr<<"exact affine raw calibration constraints "<<n<<" allowed "<<back<<"\n";
}
