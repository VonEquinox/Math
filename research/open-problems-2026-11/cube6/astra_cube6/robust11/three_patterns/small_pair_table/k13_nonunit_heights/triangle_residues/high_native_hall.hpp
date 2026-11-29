// Fully unrestricted native H; only relabel equivalent partial diagrams, never force symmetry. Hall on fixed TRUE remaining marks uses the fact every 221 zero must be inside its known 3-mark. A 32 contributes one sign-, one sign+ and so can cover at most one unit of negative demand.
namespace HHall{
long long called=0,passed=0;I7 baseM{},pdeg{};std::vector<int>fixedQ;std::vector<std::pair<unsigned,int>> unions[24];bool valid=false;
void prepare(){valid=Fixm::active();if(!valid)return;int vs=0;for(int i=0;i<7;i++){int a=tdeg[i]+aa[i]+C0;pdeg[i]=(a%5+5)%5;if(pdeg[i]>P){valid=false;return;}vs+=pdeg[i];baseM[i]=(pdeg[i]-a)/5;}if(vs!=2*P){valid=false;return;}fixedQ.clear();for(int f=0;f<21;f++)if(pdeg[edgeP[f][0]]+pdeg[edgeP[f][1]]<=P)fixedQ.push_back(f);
 assert(hh.size()<24);for(int j=0;j<=hh.size();j++){unions[j].clear();std::vector<int>ems;for(int i=j;i<hh.size();i++)if(hh[i]==4){unsigned m=0;for(int el:tc[mm[i]])m|=1u<<el;ems.push_back(m);}assert(ems.size()<=12);std::array<int,128>num{};for(unsigned M=1;M<(1u<<ems.size());M++){unsigned U=0;for(unsigned x=M;x;x&=x-1)U|=ems[__builtin_ctz(x)];num[U]=std::max(num[U],__builtin_popcount(M));}for(int m=1;m<128;m++)if(num[m])unions[j].emplace_back(m,num[m]);}}
bool pass(int next){if(!Fixm::active())return true;called++;if(!valid)return false;int e=0,c=0;for(int j=next;j<hh.size();j++){e+=hh[j]==4;c+=hh[j]==2;}
 for(int f:fixedQ){int a=edgeP[f][0],b0=edgeP[f][1],neg=0,capTot=0;std::array<int,7> cap{};bool ok=true;for(int i=0;i<7;i++){int v=baseM[i]-north[i]+south[i]-2*nE[i]-((a==i||b0==i)?(k-h)/5:0);if(v<(-c)||v>b+2*e+c){ok=false;break;}neg+=std::max(0,-v);capTot+=(cap[i]=(v+c)/2);}if(!ok||neg>c||capTot<e)continue;
  for(auto[m,n]:unions[next]){int ca=0;for(;m;m&=m-1)ca+=cap[__builtin_ctz(m)];if(ca<n){ok=false;break;}}if(ok){passed++;return true;}}return false;}
}

