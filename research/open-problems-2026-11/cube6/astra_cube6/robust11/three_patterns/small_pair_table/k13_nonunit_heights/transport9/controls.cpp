#define BOUNDARY_CONTROL
#include "LOW_TRANSPORT.cpp"
int main(){targetK=13;::init();L::init();I::init();init22();for(int t=0;t<35;t++){ri[tr[t]]=t;int n=0;for(int k=0;k<21;k++)if((edge[k]&tr[t])==edge[k])te[t][n++]=k;}for(int e=0;e<21;e++)for(int t:L::e5[e])footprints[e]|=1ull<<t;
std::mt19937 rng(3146597);for(int q=0;q<100000;q++){for(int&v:cap4)v=0;int N=1+(rng()%26);for(int z=0;z<N;z++)if(rng()%3){auto &col=I::Y[rng()%I::Y.size()];for(auto j:col.nz)cap4[j]+=col.q[j];}else cap4[rng()%35]+=3;assert(bitScreen());}
for(int t=0;t<35;t++){for(int&v:cap4)v=0;cap4[t]=2;assert(!bitScreen());}
map<vector<int>,vector<int>>pp;for(int k=0;k<462;k++){vector<int>l;for(int j:cols[k])if(j)l.push_back(j);sort(l.begin(),l.end());pp[l].push_back(k);}native_ctl=true;int counted=0;for(int repeat=0;repeat<5;repeat++)for(int e=0;e<=3;e++){vector<int> R;hi.clear();zeros.clear();auto pick=[&](vector<int>p){return pp[p][rng()%pp[p].size()];};
for(int k=0;k<2;k++)hi.push_back(pick(k?vector<int>{2,3}:repeat%2?vector<int>{1,4}:vector<int>{5}));R=hi;
for(int j=0;j<e;j++){int zz=repeat==3?0:rng()%7;zeros.push_back(zz);R.push_back(c221[zz][rng()%15]);}
sort(zeros.begin(),zeros.end());for(int j=0;j<repeat%3;j++)R.push_back(pick({1,1,3}));for(int j=0;j<8;j++)R.push_back(pick({1,1,1,2}));while(R.size()<32)R.push_back(pick({1,1,1,1,1}));native_goal={};for(int j:R)for(int k=0;k<64;k++)native_goal[k]+=fw[j][k];wh={};for(int j:hi)for(int k=0;k<64;k++)wh[k]+=fw[j][k];for(int t=0;t<35;t++)y4base[t]=native_goal[wid[127^tr[t]]];for(int t=0;t<21;t++)y2base[t]=native_goal[wid[edge[t]]];native_recovered=0;terminal();assert(native_recovered>0);counted++;}
cout<<"PASS raw 100000 feasible quartic signals, 35 infeasible single-residue tests, "<<counted<<" actual 32-plane native Walsh targets recovered and raw evaluated.\n";
}
