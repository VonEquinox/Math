// LP-assisted exact branch and bound. No floating values can exclude a branch.
// HiGHS proposes integer duals, branch order, and primal witnesses only.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
#define main ignored_search5_main
#include "search5_fast.cpp"
#undef main
using Z128=__int128_t;using Ll=long long;
const Ll SCALE=10000000;
struct Problem{vector<U>cols;vector<vector<int>>coef;vector<int> rhs,sign;vector<int>dem,slack,ids;int budget,pts,NP,NC,NR;void* h;long long nodes=0,singles=0,certs=0;bool checkPrimal=true;
 vector<int>cuts0;vector<vector<U>>solutions;
 Problem(const vector<int>&g){
  budget=M-accumulate(g.begin(),g.end(),0);for(int j=0;j<15;j++)for(int z=0;z<g[j];z++)cuts0.push_back(j);
  dem.assign(31,k);for(int j:cuts0)for(U v=cut[j];v;v&=v-1)dem[__builtin_ctz(v)]--;
  for(int&v:dem)v=max(0,v);
  for(auto p:panels){int v=p.cap;for(int j:cuts0)if((p.edge>>j)&1)v--;assert(v>=0);slack.push_back(v);}
  for(int j=0;j<(int)H.size();j++){bool ok=60-Wfix[0].score[j]<=60*M-137*k;for(int q:fails[j])if(!slack[q])ok=false;if(ok)ids.push_back(j);}
  // Eliminate exact duplicates among inequalities by retaining the tightest.
  // Subspace disappearances are upper bounds, covering of individual points lower.
  vector<int> qsel;map<vector<int>,int> caps;
  for(int q=0;q<(int)panels.size();q++)if(slack[q]>0&&slack[q]<budget){vector<int>S;
   for(int j=0;j<(int)ids.size();j++)if(!(H[ids[j]]&panels[q].reach))S.push_back(j);
   if(!S.empty()&&(!caps.count(S)||caps[S]>slack[q]))caps[S]=slack[q];}
  vector<vector<int>> above;for(auto &[S,b]:caps){above.push_back(S);}
  NC=ids.size();NP=31;NR=31+caps.size();int rn=31;
  rhs=dem;sign.assign(NR,1);coef.resize(NC);
  for(int j=0;j<NC;j++){U z=H[ids[j]];cols.push_back(z);for(U v=z;v;v&=v-1)coef[j].push_back(__builtin_ctz(v));}
  for(auto&[S,b]:caps){rhs.push_back(b);sign[rn]=-1;for(int j:S)coef[j].push_back(rn);rn++;}
  vector<double> lb(NC+NP,0),ub(NC+NP,budget),cost(NC+NP,1),rlo(NR),rup(NR);
  for(int i=0;i<NP;i++)ub[NC+i]=1000,cost[NC+i]=100;
  vector<HighsInt> starts,indices;vector<double> val;
  for(int j=0;j<NC;j++){starts.push_back(indices.size());for(int i:coef[j]){indices.push_back(i);val.push_back(1);}}
  for(int i=0;i<NP;i++){starts.push_back(indices.size());indices.push_back(i);val.push_back(1);}
  for(int i=0;i<NR;i++){if(sign[i]>0)rlo[i]=rhs[i],rup[i]=1e30;else rlo[i]=-1e30,rup[i]=rhs[i];}
  h=Highs_create();Highs_setBoolOptionValue(h,"output_flag",0);Highs_setStringOptionValue(h,"presolve","off");Highs_setIntOptionValue(h,"threads",1);Highs_setStringOptionValue(h,"solver","simplex");
  auto st=Highs_passLp(h,NC+NP,NR,indices.size(),kHighsMatrixFormatColwise,kHighsObjSenseMinimize,0,cost.data(),lb.data(),ub.data(),rlo.data(),rup.data(),starts.data(),indices.data(),val.data());assert(st==0);
 }
 ~Problem(){Highs_destroy(h);}
 void rec(vector<int>I,vector<int>L,vector<int>R, bool warm=false){ // I = free variables; fixed variables remain at their bounds.
  ++nodes;for(int j=0;j<NC;j++){if(L[j]>R[j])return;Highs_changeColBounds(h,j,L[j],R[j]);}
  int nL=accumulate(L.begin(),L.end(),0);if(nL>budget)return;
  if(nL==budget){for(int i=0;i<31;i++){int hit=0;for(int j=0;j<NC;j++)if(cols[j]>>i&1)hit+=L[j];if(hit<dem[i])return;}
   vector<U>sol;for(int j=0;j<NC;j++)for(int t=0;t<L[j];t++)sol.push_back(cols[j]);sort(sol.begin(),sol.end());solutions.push_back(move(sol));singles++;return;}
  if(I.empty()) return; // all fixed; if sum<budget it is not a size-budget multiset.
  Highs_run(h);std::vector<double>x(NC+NP),dual(NR);Highs_getSolution(h,x.data(),nullptr,nullptr,dual.data());int ms=Highs_getModelStatus(h);
  // Certified integer dual using finite variable bounds, artificial variables ignored.
  vector<Ll> y(NR),rc(NC,SCALE); Z128 bound=0;
  for(int i=0;i<NR;i++)if(ms==kHighsModelStatusOptimal&&isfinite(dual[i])&&abs(dual[i])<10000){
   y[i]=max<Ll>(0,llround(sign[i]*dual[i]*SCALE))*sign[i];bound+=(Z128)rhs[i]*y[i];}
  for(int j=0;j<NC;j++){for(int i:coef[j])rc[j]-=y[i];bound+=(Z128)rc[j]*(rc[j]>=0?L[j]:R[j]);}
  Z128 margin=(Z128)budget*SCALE-bound;if(margin<0){certs++;return;}
  bool tightened=false;for(int j:I)if(rc[j]){Z128 diff=margin/abs(rc[j]);
    if(diff<R[j]-L[j]){if(rc[j]>0)R[j]=L[j]+(int)diff;else L[j]=R[j]-(int)diff;tightened=true;}}
  I.erase(remove_if(I.begin(),I.end(),[&](int j){return L[j]==R[j];}),I.end());
  if(tightened){rec(move(I),move(L),move(R));return;}
  // Only genuine integer solutions pass: row quotas checked and row sums witnessed.
  vector<int>nearest(NC);bool integral=(ms==kHighsModelStatusOptimal);
  int pick=-1;double best=-1.;for(int j=0;j<NC;j++){bool sane=isfinite(x[j])&&abs(x[j])<100000;if(!sane){integral=false;continue;}
   nearest[j]=lround(x[j]);if(nearest[j]<L[j]||nearest[j]>R[j])integral=false;
   double fract=abs(x[j]-nearest[j]);if(fract>1e-7)integral=false;
   if(L[j]<R[j]&&x[j]>L[j]+1e-7&&x[j]<R[j]-1e-7&&fract>best){pick=j;best=fract;}}
  int sum=accumulate(nearest.begin(),nearest.end(),0);if(sum!=budget)integral=false;
  if(integral){vector<int>hits(NR);for(int j=0;j<NC;j++)for(int i:coef[j])hits[i]+=nearest[j];
   for(int i=0;i<NR;i++)if(sign[i]*(hits[i]-rhs[i])<0)integral=false;}
  if(integral){vector<U>s;for(int j=0;j<NC;j++)for(int t=0;t<nearest[j];t++)s.push_back(cols[j]);sort(s.begin(),s.end());solutions.push_back(move(s));
   // Any other solution of the same size has first j with xj < nearest[j].
   for(int j:I)if(nearest[j]>L[j]){auto r=R;r[j]=nearest[j]-1;rec(I,L,move(r));L[j]=nearest[j];}return;}
  if(I.empty())return;
  if(pick<0||best<1e-7){pick=*min_element(I.begin(),I.end(),[&](int a,int b){return R[a]-L[a]<R[b]-L[b];});}
  int z=(!isfinite(x[pick])||best<1e-7)?(L[pick]+R[pick])/2:floor(x[pick]);z=max(L[pick],min(R[pick]-1,z));assert(L[pick]<=z&&z<R[pick]);auto r=R;r[pick]=z;rec(I,L,move(r));L[pick]=z+1;rec(move(I),move(L),move(R));
 }
 void run(){vector<int>idx(NC);iota(idx.begin(),idx.end(),0);rec(idx,vector<int>(NC,0),vector<int>(NC,budget));sort(solutions.begin(),solutions.end());assert(unique(solutions.begin(),solutions.end())==solutions.end());}
};
int main(int ac,char**av){
 if(ac<7)return 2;k=atoi(av[1]);M=atoi(av[2]);int lo=atoi(av[3]),hi=atoi(av[4]);string src=av[5],out=av[6];
 ifstream fs(src+"/masks5.txt");U z;while(fs>>z)if(cnt(z)<16)H.push_back(z);assert(H.size()==2614);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int e=(1<<i)|(1<<j);cutv.push_back(e);U m=0;for(int x=1;x<32;x++)if(cnt(x&e)==1)m|=1u<<(x-1);cut.push_back(m);}
 initParts();initWeights();ifstream gf(src+"/mg-"+to_string(k)+"-"+to_string(M)+".txt");ofstream ou(out);int id,E,roots=0;long long nodes=0,sols=0;
 while(gf>>id>>E){vector<int>g(15);for(int&x:g)gf>>x;if(id<lo||id>=hi)continue;Problem p(g);p.run();nodes+=p.nodes;sols+=p.solutions.size();roots++;
  for(auto s:p.solutions){ou<<id;for(int j:p.cuts0)s.push_back(cut[j]);sort(s.begin(),s.end());for(U m:s)ou<<' '<<m;ou<<'\n';}ou.flush();
  cout<<id<<" nodes "<<p.nodes<<" covers "<<p.solutions.size()<<" root cols "<<p.NC<<endl;
 }cout<<"TOTAL "<<roots<<" nodes "<<nodes<<" covers "<<sols<<endl;
}
