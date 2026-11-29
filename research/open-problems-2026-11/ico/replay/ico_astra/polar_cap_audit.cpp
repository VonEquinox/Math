// Independent no-deadline checker, no private-cell determinants, no LP, no quota sorting.
// Work in remaining LOSS relative to L fictitious perfect M-charge faces; boolean coverage uses immutable bitsets.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std; using I=int64_t;
using Cells=bitset<1000>;using Q=array<I,32>;
struct Face{Cells cells;Q cap;};
vector<Face> F;Cells universe;int n;I M;long long nodes,fulls;
I total(Q const&q){return accumulate(q.begin(),q.end(),I(0));}
bool solve(vector<int> pool,Cells const&covered,Q const&left,int L){
 ++nodes;I need=total(left);
 if(!L){if((covered&universe)==universe&&need==0){++fulls;return true;}return false;}
 I loss=L*M-need;if(loss<0)return false;
 vector<int> survivors,score(n);Q all{};Cells covered_possible=covered;
 for(int f:pool){I lost=M;for(int j=0;j<32;j++)lost-=min(F[f].cap[j],left[j]);if(lost>loss)continue;
 survivors.push_back(f);covered_possible|=F[f].cells;for(int j=0;j<32;j++)all[j]+=F[f].cap[j];
 for(int e=0;e<n;e++)if(F[f].cells.test(e))score[e]++;
 }
 if((int)survivors.size()<L||covered_possible!=universe)return false;
 for(int j=0;j<32;j++)if(all[j]<left[j])return false;
 vector<int> pivot;int opt=survivors.size()+1;
 for(int e=n-1;e>=0;e--)if(!covered.test(e)&&score[e]<opt){opt=score[e];pivot.clear();for(int f:survivors)if(F[f].cells.test(e))pivot.push_back(f);}
 if(pivot.empty())for(int j=31;j>=0;j--)if(left[j]>0){vector<int> a;for(int f:survivors)if(F[f].cap[j]>0)a.push_back(f);if((int)a.size()<opt){opt=a.size();pivot.swap(a);}}
 if(pivot.empty())return false;
 // Partition every not-yet-eliminated completion by its last (reverse ID) selected pivot face.
 for(auto it=pivot.rbegin();it!=pivot.rend();++it){int f=*it;auto a=find(survivors.begin(),survivors.end(),f);assert(a!=survivors.end());survivors.erase(a);
 Q next=left;for(int j=0;j<32;j++)next[j]=max(I(0),next[j]-F[f].cap[j]);
 if(solve(survivors,covered|F[f].cells,next,L-1))return true;}
 return false;
}
int main(){int r;Q d;cin>>n>>r;assert(0<n&&n<=1000);for(int i=0;i<n;i++)universe.set(i);for(auto &t:d)cin>>t;
 for(int i=0;i<n;i++){int z,v;cin>>z;while(z--)cin>>v;}
 F.resize(r);for(auto &f:F){int z,a;cin>>z;while(z--){cin>>a;f.cells.set(a);}for(auto &v:f.cap)cin>>v;M=max(M,total(f.cap));}assert(cin&&total(d)>10*M);
 vector<int> P(r);iota(P.begin(),P.end(),0);bool yes=solve(P,{},d,11);cout<<(yes?"SUPPORT":"NONE")<<" independent reverse-pivot loss-budget enumeration, nodes "<<nodes<<" complete quota+cell covers "<<fulls<<" (no private-pair tests)\n";}
