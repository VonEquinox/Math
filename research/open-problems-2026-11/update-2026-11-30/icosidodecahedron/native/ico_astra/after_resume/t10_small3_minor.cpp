/* A unique residual-sign original source must serve every small-axis
   failure. Propagate its real forced-zero variables over all other balance
   equations. Modular full-column-rank refutes the survivor exactly;
   modular apparent rank deficiency alone is never interpreted as infeasibility. */
#include <algorithm>
#include <array>
#include <iostream>
#include <cstdint>
#include <vector>
using U=uint32_t;
U P[30],Q[30]; 
int main(){for(int j=0;j<30;j++)std::cin>>P[j]>>Q[j];
 U D,u;int k,n0;while(std::cin>>D>>k>>n0){
  U F=~0u;for(int j=0;j<30;j++)if(D>>j&1)F&=~(P[j]|Q[j]);
  int step[3]={};long long ranktest=0;
  for(int ab=0;ab<n0;ab++){
   std::cin>>u;U m=F;
   bool ch=true;while(ch){
    U z=m;
    for(int j=0;j<30;j++)if(!(u>>j&1)){
     if(!(m&P[j]))m&=~Q[j];
     if(!(m&Q[j]))m&=~P[j];
    }
    ch=z!=m;
   }
   bool ok=!!m;for(int j=0;j<30;j++)if((u>>j&1)&&!(m&(P[j]|Q[j])))ok=false;
   if(!ok){++step[0];continue;}
   int r=0,n=__builtin_popcount(m);
   // Two orderings of actual equations are exact over mod 251; full
   // modular column rank suffices to imply full rational column rank.
   const int mod=251;int B[32][32]={},pos[32],sm=0;
   for(int i=0;i<32;i++)if(m>>i&1)pos[sm++]=i;
   for(int j=0;j<30;j++)if(!(u>>j&1)){
    for(int i=0;i<n;i++){int l=pos[i];B[r][i]=(P[j]>>l&1)?1:(Q[j]>>l&1)?250:0;}
    ++r;
   }
   int t=0;for(int c=0;c<n;c++){
    int h=t;while(h<r&&!B[h][c])++h;if(h==r)continue;
    for(int i=c;i<n;i++)std::swap(B[h][i],B[t][i]);
    int s=1;while(s*B[t][c]%mod!=1)++s;
    for(int i=t+1;i<r;i++)if(B[i][c]){int f=B[i][c]*s%mod;for(int j=c;j<n;j++)B[i][j]=(B[i][j]+mod*mod-f*B[t][j])%mod;}
    ++t;
   }
   if(t==n){++step[1];continue;}
   ++step[2];std::cout<<"P "<<D<<" "<<u<<" "<<m<<" "<<t<<"\\n";
  }
  std::cout<<"Q "<<D<<" "<<k<<" "<<n0<<" "<<step[0]<<" "<<step[1]<<" "<<step[2]<<std::endl;
 }
}
