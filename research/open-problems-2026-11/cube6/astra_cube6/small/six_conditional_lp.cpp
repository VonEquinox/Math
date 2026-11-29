// Six-dimensional feasibility: all prohibitions exact; LP finds rounded duals or possible branches only.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using U=uint64_t;using Z128=__int128_t;using Ll=long long;
const Ll SCALE=10000000;vector<U>all;int K,M,delta;vector<int> wt;U layer[4]={};int pc(U s){return __builtin_popcountll(s);}
struct Part{int edges,cap,b;U reach;};vector<Part>parts;
struct Problem{
 int budget,NC,NP,NR;void*h;vector<int> ids,dem;vector<U>cols;vector<int>sign,rhs,CL,CR;vector<vector<pair<int,int>>>coef;
 long long nodes=0,certs=0,singles=0,limit;bool incomplete=false;vector<vector<int>>solutions;
 Problem(vector<int> ds,int graph,int h1,vector<int> ii,long long maxnodes,int pl){
  dem=ds;budget=h1;ids=ii;limit=maxnodes;NC=ii.size();NP=1;
  for(int j:ids)cols.push_back(all[j]);coef.resize(NC);sign.assign(63,1);rhs=dem;
  for(int j=0;j<NC;j++)for(U z=cols[j];z;z&=z-1)coef[j].push_back({__builtin_ctzll(z),1});
  auto add=[&](int sg,int b,const vector<int>&val){int r=rhs.size();rhs.push_back(b);sign.push_back(sg);for(int j=0;j<NC;j++)if(val[j])coef[j].push_back({r,val[j]});};
  {vector<int>vals;for(int j:ids)vals.push_back(60-wt[j]);add(-1,delta,vals);}// weight-1 deficit on individual planes
  for(auto p:parts){int room=p.cap-pc(graph&p.edges);if(room<0)abort();
   if(room<=0||room>pl||room>=budget)continue;vector<int>hit(NC),miss(NC);int n=0;
   for(int j=0;j<NC;j++){hit[j]=(cols[j]&p.reach)!=0;miss[j]=1-hit[j];n+=miss[j];}
   if(!n)continue;
   // Σhit ≥ budget-room is equivalent in an exactly budget-sized multiset.
   add(1,budget-room,hit);
  }
  assert(K==7&&M==18);int e=pc(graph);array<U,21>m{};int ei=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){int vi=0;for(int y=1;y<128;y++)if(pc(y)<=3){if(!((y>>a^y>>b)&1))m[ei]|=1ULL<<vi;vi++;}ei++;}
  for(int ep=0;ep<21;ep++)if((graph>>ep&1)&&e<7){vector<int>x;for(U v:cols)x.push_back(pc(v&m[ep])==16);add(1,7-e,x);}
  for(int t=17;t<=39;t++){vector<int>x;for(int j:ids)x.push_back((wt[j]<60&&wt[j]<=t)+(wt[j]<60&&wt[j]<=79-t));add(-1,2,x);}
  {vector<int>x;for(int j:ids)x.push_back(wt[j]<60);add(-1,2,x);}
  NR=rhs.size();CL.assign(NC,0);CR.assign(NC,budget);
  vector<double> lb(NC+1,0),ub(NC+1,budget),cost(NC+1,1),rlo(NR),rup(NR);
  ub[NC]=1000;cost[NC]=1000;
  vector<HighsInt>starts,indices;vector<double>val;
  for(int j=0;j<NC;j++){starts.push_back(indices.size());for(auto [i,z]:coef[j]){indices.push_back(i);val.push_back(z);}}
  starts.push_back(indices.size());for(int i=0;i<NR;i++)if(sign[i]>0){indices.push_back(i);val.push_back(1);}
  for(int i=0;i<NR;i++){if(sign[i]>0)rlo[i]=rhs[i],rup[i]=1e30;else rlo[i]=-1e30,rup[i]=rhs[i];}
  h=Highs_create();Highs_setBoolOptionValue(h,"output_flag",0);Highs_setStringOptionValue(h,"presolve","off");Highs_setIntOptionValue(h,"threads",1);Highs_setStringOptionValue(h,"solver","simplex");
  auto st=Highs_passLp(h,NC+NP,NR,indices.size(),kHighsMatrixFormatColwise,kHighsObjSenseMinimize,0,cost.data(),lb.data(),ub.data(),rlo.data(),rup.data(),starts.data(),indices.data(),val.data());assert(st==0);
 }
 ~Problem(){Highs_destroy(h);}
 void rec(vector<int>I,vector<int>L,vector<int>R, bool warm=false){ // I = free variables; fixed variables remain at their bounds.
  if(nodes>=limit){incomplete=true;return;}++nodes;for(int j=0;j<NC;j++){if(L[j]>R[j])return;if(L[j]!=CL[j]||R[j]!=CR[j]){Highs_changeColBounds(h,j,L[j],R[j]);CL[j]=L[j];CR[j]=R[j];}}
  int nL=accumulate(L.begin(),L.end(),0);if(nL>budget)return;
  if(nL==budget){for(int i=0;i<63;i++){int hit=0;for(int j=0;j<NC;j++)if(cols[j]>>i&1)hit+=L[j];if(hit<dem[i])return;}
   vector<int>sol;for(int j=0;j<NC;j++)for(int t=0;t<L[j];t++)sol.push_back(ids[j]);sort(sol.begin(),sol.end());solutions.push_back(move(sol));singles++;limit=0;return;}
  if(I.empty()) return; // all fixed; if sum<budget it is not a size-budget multiset.
  Highs_run(h);std::vector<double>x(NC+NP),dual(NR);Highs_getSolution(h,x.data(),nullptr,nullptr,dual.data());int ms=Highs_getModelStatus(h);
  // Certified integer dual using finite variable bounds, artificial variables ignored.
  vector<Ll> y(NR),rc(NC,SCALE); Z128 bound=0;
  for(int i=0;i<NR;i++)if(ms==kHighsModelStatusOptimal&&isfinite(dual[i])&&abs(dual[i])<10000){
   y[i]=max<Ll>(0,llround(sign[i]*dual[i]*SCALE))*sign[i];bound+=(Z128)rhs[i]*y[i];}
  for(int j=0;j<NC;j++){for(auto [i,z]:coef[j])rc[j]-=y[i]*z;bound+=(Z128)rc[j]*(rc[j]>=0?L[j]:R[j]);}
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
  if(integral){vector<int>hits(NR);for(int j=0;j<NC;j++)for(auto [i,z]:coef[j])hits[i]+=z*nearest[j];
   for(int i=0;i<NR;i++)if(sign[i]*(hits[i]-rhs[i])<0)integral=false;}
  if(integral){vector<int>s;for(int j=0;j<NC;j++)for(int t=0;t<nearest[j];t++)s.push_back(ids[j]);sort(s.begin(),s.end());solutions.push_back(move(s));limit=0;return;
   // Any other solution of the same size has first j with xj < nearest[j].
   for(int j:I)if(nearest[j]>L[j]){auto r=R;r[j]=nearest[j]-1;rec(I,L,move(r));L[j]=nearest[j];}return;}
  if(I.empty())return;
  if(pick<0||best<1e-7){pick=*min_element(I.begin(),I.end(),[&](int a,int b){return R[a]-L[a]<R[b]-L[b];});}
  int z=(!isfinite(x[pick])||best<1e-7)?(L[pick]+R[pick])/2:floor(x[pick]);z=max(L[pick],min(R[pick]-1,z));assert(L[pick]<=z&&z<R[pick]);auto r=R;r[pick]=z;rec(I,L,move(r));L[pick]=z+1;rec(move(I),move(L),move(R));
 }
 void run(){vector<int>idx(NC);iota(idx.begin(),idx.end(),0);rec(idx,vector<int>(NC,0),vector<int>(NC,budget));sort(solutions.begin(),solutions.end());assert(unique(solutions.begin(),solutions.end())==solutions.end());}
};
int main(int ac,char**av){
 if(ac<6)return 2;K=atoi(av[1]);M=atoi(av[2]);long long limit=atoll(av[3]);int pl=atoi(av[4]);string pre=av[5],inlist=av[6];delta=60*M-147*K;
 {int a,c,b;U reach;ifstream f(pre+".parts");while(f>>a>>reach>>c>>b)parts.push_back({a,c,b,reach});}
 {ifstream f("nonedge.bin",ios::binary);U z;while(f.read((char*)&z,8))all.push_back(z);}assert(all.size()==223538);
 int ix=0;for(int s=1;s<128;s++)if(pc(s)<=3)layer[pc(s)]|=1ull<<ix++;
 for(auto z:all)wt.push_back(10*pc(z&layer[1])+2*pc(z&layer[2])+pc(z&layer[3]));
 vector<int>graphs,hs;vector<vector<int>>ds;
 {ifstream f(pre+".graphs");int i,g,E,o,n;while(f>>i>>g>>E>>o>>n){graphs.push_back(g);hs.push_back(M-E);ds.emplace_back(63);for(int &v:ds.back())f>>v;}}
 ifstream input(inlist);int id,n,ng=0,ndone=0;long long tot=0;while(input>>id>>n){vector<int>ids(n);for(int&i:ids)input>>i;bool complete=true;long long N=0;
  if(n){Problem p(ds[id],graphs[id],hs[id],ids,limit,pl);p.run();N=p.nodes;complete=!p.incomplete;
   if(p.solutions.size()){cout<<"WITNESS "<<id<<" g "<<graphs[id]<<endl;for(int j:p.solutions.front())cout<<j<<" ";cout<<endl;return 0;}}
  cout<<id<<" cols "<<n<<" cert "<<complete<<" nodes "<<N<<endl;tot+=N;ndone+=complete;ng++;}
 cout<<"TOTAL "<<ng<<" closed "<<ndone<<" nodes "<<tot<<endl;
}
