#include <iostream>
#include <cassert>
#include <cstdint>
#include <vector>
using namespace std;int main(){ios::sync_with_stdio(false);cin.tie(nullptr);int n,m,k;cin>>n>>m>>k;uint32_t r[32];for(auto& s:r)cin>>s;using TT=int[32][5][64];TT *tab=new TT[k];vector<int> requested(k),big(k),num(k);for(int g=0;g<k;g++){cin>>requested[g];for(auto &a:tab[g])for(auto &b:a)for(auto& z:b)cin>>z;}assert(m==32);int valid=0;while(n--){uint32_t c;cin>>c;if(!c)continue;bool used=false;int sums[20]={};assert(k<20);for(int i=0;i<32;i++)if((r[i]&c)==c){used=true;for(int s=0;s<5;s++){int w=(c>>(6*s))&63;for(int u=0;u<k;u++)sums[u]+=tab[u][i][s][w];}}if(!used)continue;valid++;for(int u=0;u<k;u++){if(sums[u]>big[u]){big[u]=sums[u];num[u]=1;}else if(sums[u]==big[u])num[u]++;}}assert(valid==1509714);cout<<"VERIFIED all "<<valid<<" maximal support rectangles without any group reduction\n";for(int u=0;u<k;u++){assert(big[u]==requested[u]);cout<<"case "<<u<<" max="<<big[u]<<" attained="<<num[u]<<"\n";}}
