// Whole true 311 direction projection. g_i counts actual negative (-2) labels.
// Deg(inc(S))_i=4*(D_i-g_i)+2d, so 3Q_i = 2(k-b-u_i)+6D_i-Deg(A*)_i + 2o_i-4g_i.
// Project away graph orientation only as a necessary condition; below usual exact inverse still recovers every sheet.
namespace NegD{
using U=uint32_t;using M=unsigned long long;constexpr U inc(int i){return U(1)<<(4*i);} bool on;U used;long long tested=0,passed=0,raws=0,killed=0;std::unordered_set<U> legal[25];int first,last,dc,ngraph;std::array<int,7>A{},Dg{};M slots[7][16],lim;
void scan(int i,int rem,U g,M os){if(!os)return;if(i==7){if(!rem&&(os>>(2*b)&1))legal[last].insert(g);return;}for(int v=0;v<=std::min(rem,Dg[i]);v++){M mask=slots[i][v],ns=0;for(;mask;mask&=mask-1)ns|=os<<__builtin_ctzll(mask);ns&=lim;if(ns)scan(i+1,rem-v,g+inc(i)*v,ns);}}
bool prepare(int at){on=Fixm::active()&&cnt[3]>=3&&cnt[3]<=12&&b<=8&&cnt[5]<=15;if(!on)return true;tested++;used=0;dc=cnt[3];first=at;last=(int)hh.size();assert(last-at==dc&&last<25);for(int l=first;l<=last;l++)legal[l].clear();Dg={};A={};for(int j=at;j<last;j++){assert(hh[j]==3);for(int i:tc[mm[j]])Dg[i]++;}for(int e=0;e<21;e++){int a=astnum[e];if(a%3)return false;for(int i:edgeP[e])A[i]-=a/3;}
 for(int i=0;i<7;i++)A[i]+=2*(k-b-ones[i])+6*Dg[i];if(std::accumulate(A.begin(),A.end(),0)+4*b-4*dc!=12*cnt[5])return false;
 lim=(M(1)<<(2*b+1))-1;
 for(int edge:Fixm::Q){auto ngp=Fixm::Nz[edge];for(int i=0;i<7;i++)for(int g=0;g<=Dg[i];g++){slots[i][g]=0;for(int o=ngp[i];o<=b;o++){int v=A[i]+2*o-4*g;if(v>=0&&v<=3*cnt[5]&&v%3==0)slots[i][g]|=M(1)<<o;}}scan(0,dc,0,1);}
 for(int j=last-1;j>=first;j--)for(U v:legal[j+1])for(int i:tc[mm[j]])if(v/ inc(i)%16)legal[j].insert(v-inc(i));if(!legal[first].count(0))return false;passed++;return true;}
U key(int r){if(!on)return 0;int t=0;while(t<7&&rr[r].c[t]!=-2)t++;assert(t<7);return inc(t);}
}
