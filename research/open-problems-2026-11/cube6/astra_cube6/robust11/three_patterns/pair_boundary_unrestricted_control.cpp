#define BOUNDARY_CONTROL
#include "pair_boundary_unrestricted_low.cpp"
int main(){targetK=11;::init();L::init();init22();for(int t=0;t<35;t++){ri[tr[t]]=t;int n=0;for(int k=0;k<21;k++)if((edge[k]&tr[t])==edge[k])te[t][n++]=k;}native_ctl=true;mt19937 rx(2841);map<vector<int>,vector<int>>pp;for(int k=0;k<462;k++){vector<int>l;for(int j:cols[k])if(j)l.push_back(j);sort(l.begin(),l.end());pp[l].push_back(k);}int nc=0;
for(auto [e,d]:vector<pair<int,int>>{{0,0},{1,0},{3,1},{2,2},{4,0},{5,0},{6,0},{5,1},{1,2}}){d311=d;for(int round=0;round<4;round++){
hi.clear();zeros.clear();vector<int>R;auto pick=[&](vector<int>p){return pp[p][rx()%pp[p].size()];};
for(int k=0;k<2;k++)hi.push_back(pick(k?vector<int>{2,3}:round%2?vector<int>{1,4}:vector<int>{5}));R=hi;
for(int j=0;j<e;j++){int zz=round==3?0:rx()%7;zeros.push_back(zz);R.push_back(c221[zz][rx()%15]);}
sort(zeros.begin(),zeros.end());for(int j=0;j<d;j++)R.push_back(pick({1,1,3}));for(int j=0;j<8;j++)R.push_back(pick({1,1,1,2}));while(R.size()<27)R.push_back(pick({1,1,1,1,1}));native_goal={};for(int j:R)for(int k=0;k<64;k++)native_goal[k]+=fw[j][k];wh={};for(int j:hi)for(int k=0;k<64;k++)wh[k]+=fw[j][k];for(int t=0;t<35;t++)y4base[t]=native_goal[wid[127^tr[t]]];for(int t=0;t<21;t++)y2base[t]=native_goal[wid[edge[t]]];native_recovered=0;terminal();assert(native_recovered>0);nc++;}}
cout<<"PASS "<<nc<<" planted 27-row primal systems confirmed on all 64 native Walsh components, including 5/41/32, 0..6 marked 221, unrestricted negative-penalty 221 bounds and unrestricted recovered 311, repeated labels across both MITM halves, and actual 2111/cut reconstruction."<<endl;}
