// Through the native pointwise identity, once the true 221 zero and true 32 two large positions are known, all seven 41 zero counts for every viable q are precomputed INDEPENDENTLY of the still unselected 311 true rows and all Y. Does not assume S7 invariance of a factorization.
namespace Fixm{
std::vector<int>Q;std::array<I7,21> Nz;I7 Pd{};long long tried=0,pass=0;
bool active(){return (k-h)%5==0&&P<5;}
bool prepare(){Q.clear();tried++;I7 m{};int sum=0,sumdeg=0;for(int i=0;i<7;i++){
 int s=tdeg[i]+aa[i]+C0;int vt=(s%5+5)%5;if(vt>P)return false;Pd[i]=vt;sumdeg+=vt;int v=(vt-s)/5-north[i]+south[i]-2*nE[i];m[i]=v;sum+=v;}
 if(sumdeg!=2*P||sum!=b+2*((k-h)/5))return false;
 for(int e=0;e<21;e++){int u=edgeP[e][0],v=edgeP[e][1];if(Pd[u]+Pd[v]>P)continue;auto ns=m;ns[u]-=(k-h)/5;ns[v]-=(k-h)/5;bool ok=true;for(int a:ns)if(a<0||a>b)ok=false;if(!ok)continue;Nz[e]=ns;Q.push_back(e);}if(!Q.empty())pass++;return !Q.empty();}
void after(){for(int e:Q){if(got)return;bool ok=true;for(int i=0;i<7;i++)if(Nz[e][i]>od[i]){ok=false;break;}if(!ok)continue;pd=Pd;ng=Nz[e];qq=e;
 for(int i=0;i<7;i++)assert(sL[i]+b-od[i]-6*qo[i]+5*ng[i]+((i==edgeP[e][0]||i==edgeP[e][1])?k-h:0)==pd[i]);
 products();}}
}

