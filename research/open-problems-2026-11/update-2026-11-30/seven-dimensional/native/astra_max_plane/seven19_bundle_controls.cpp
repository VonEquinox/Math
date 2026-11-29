#define main proof_engine_main
#include "seven19_bundle_exact.cpp"
#undef main
#include <random>
int main(){
 std::mt19937 rr(20261129);L=2;useAffine=true;sec.assign(12,S{0,1,2,3,4,5,6});int pow=1;for(int i=0;i<7;i++)pw[i]=pow,pow*=3;local.assign(pow,1);int ok=0,bad=0;long long passed=0;
 for(int it=0;it<180;it++){ng=1+rr()%5;vector<int>sz(ng);R init{};for(int p=0;p<128;p++)init[p]=2;for(int e=0;e<ng;e++){order[e]=e;sz[e]=1+rr()%4;bb[e].b.assign(sz[e],B{});for(auto&b:bb[e].b){for(int p=0;p<7;p++)b.x[p]=rr()%3;}}for(int p=0;p<7;p++)init[p]=(rr()%2?ng:rr()%(2*ng+3));long long naive=0;auto recb=[&](auto&&self,int i,R s)->void{if(i==ng){naive+=Native2::allow(s);return;}for(auto&b:bb[i].b){R t=s;for(int j=0;j<127;j++)t[j]-=b.x[j];self(self,i+1,t);}};recb(recb,0,init);hits=0;CSP::start(init);assert(hits==naive);ok+=hits>0;bad+=!hits;passed+=hits;}
 cout<<"PASS exhaustive direct row choices exactly match strengthened integer bundle CSP on "<<ok<<" positive controls and "<<bad<<" negative controls, "<<passed<<" surviving physical two-plane completions' profiles.\n";
}
