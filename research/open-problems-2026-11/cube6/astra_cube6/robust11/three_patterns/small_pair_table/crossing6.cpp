// All 53 published intermediate cover lists x 6 split labels; do not quotient by S5.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using P=array<int,7>;using V=array<int,63>;
U cv(const P& a,int d){U m=0;for(int x=1;x<64;x++){int z=0;for(int j=0;j<6;j++)if(x>>j&1)z+=a[j];if(z==d)m|=1ull<<(x-1);}return m;}
vector<U> cols;
struct Test{long long nodes=0;bool yes=false;array<U,15>witness={};
 void dfs(vector<vector<U>> cand,const vector<int>&idx,V need){
   ++nodes;bool done=true;for(int v:need)if(v>0)done=false;if(done){yes=true;return;}
   int n=idx.size();if(!n)return;
   vector<U>must(n);for(;;){
     V upper{};vector<U>supp(n,0);bool change=false;
     for(int j=0;j<n;j++){if(cand[j].empty())return;for(auto c:cand[j])supp[j]|=c;U m=supp[j];while(m){int i=__builtin_ctzll(m);m&=m-1;upper[i]++;}}
     U eq=0;for(int i=0;i<63;i++){if(need[i]>upper[i])return;if(need[i]>0&&need[i]==upper[i])eq|=1ull<<i;}
     for(int j=0;j<n;j++){U req=eq&supp[j];int old=cand[j].size();cand[j].erase(remove_if(cand[j].begin(),cand[j].end(),[&](U c){return (c&req)!=req;}),cand[j].end());if(cand[j].empty())return;if((int)cand[j].size()<old)change=true;}
     if(!change)break;
   }
   // independent search: pick the legal group having fewest options, then exhaust it.
   int q=0;for(int j=1;j<n;j++)if(cand[j].size()<cand[q].size())q=j;
   auto sub=cand;sub.erase(sub.begin()+q);auto rest=idx;rest.erase(rest.begin()+q);
   for(U m:cand[q]){V d=need;for(U s=m;s;s&=s-1)d[__builtin_ctzll(s)]--;dfs(sub,rest,d);if(yes){witness[idx[q]]=m;return;}}
 }
};
int main(int ac,char**v){string path=ac>1?v[1]:".";ifstream fs(path+"/classes.txt");int d,wt;while(fs>>d>>wt){P a;for(auto&x:a)fs>>x;do cols.push_back(cv(a,d));while(next_permutation(a.begin(),a.end()));}sort(cols.begin(),cols.end());assert(cols.size()==223559&&adjacent_find(cols.begin(),cols.end())==cols.end());
 ifstream fc(path+"/all144k6.txt");U h[14];long long tot=0;int ct=0,big=0;
 while(fc>>h[0]){for(int j=1;j<14;j++)fc>>h[j];U tight=0;
  for(int i=0;i<31;i++){int c=0;for(auto m:h)c+=(m>>i)&1;assert(c>=6);if(c==6)tight|=1ull<<i;}
  vector<vector<U>> cands(14);for(int j=0;j<14;j++){U req=h[j]&tight;for(U m:cols){U low=m&0x7fffffffull;if((low&~h[j])==0 && (low&req)==req)cands[j].push_back(m);}big=max(big,(int)cands[j].size());}
  V nd;for(int i=0;i<63;i++)nd[i]=(i<31?6:5);
  vector<int>idx={0,1,2,3,4,5,6,7,8,9,10,11,12,13};for(int label=0;label<5;label++){int hole=32|(1<<label);V marked=nd;marked[hole-1]=0;Test S;S.dfs(cands,idx,marked);tot+=S.nodes;if(S.yes){cerr<<"FEASIBLE "<<ct<<" "<<hole<<endl;for(int j=0;j<14;j++)cout<<S.witness[j]<<endl;return 0;}}ct++;
 }assert(ct==144);cout<<"PASS: all 144 pointed envelopes x 5 other short labels, 223559 original normals, max group "<<big<<", exact nodes "<<tot<<", zero extensions"<<endl;
}
