from pathlib import Path
s=Path('enumerate5_lp.cpp').read_text()
rec=s[s.index(' void rec('):s.index('\n};\nint main(')]
rec=rec.replace('++nodes;for(int j=0;j<NC;j++){if(L[j]>R[j])return;Highs_changeColBounds(h,j,L[j],R[j]);}', '''if(nodes>=limit){incomplete=true;return;}++nodes;for(int j=0;j<NC;j++){if(L[j]>R[j])return;if(L[j]!=CL[j]||R[j]!=CR[j]){Highs_changeColBounds(h,j,L[j],R[j]);CL[j]=L[j];CR[j]=R[j];}}''')
rec=rec.replace('i<31;i++','i<63;i++').replace('vector<U>sol','vector<int>sol').replace('vector<U>s;','vector<int>s;').replace('sol.push_back(cols[j])','sol.push_back(ids[j])').replace('s.push_back(cols[j])','s.push_back(ids[j])')
rec=rec.replace('for(int i:coef[j])rc[j]-=y[i]','for(auto [i,z]:coef[j])rc[j]-=y[i]*z').replace('for(int i:coef[j])hits[i]+=nearest[j]','for(auto [i,z]:coef[j])hits[i]+=z*nearest[j]')
rec=rec.replace('solutions.push_back(move(sol));singles++;return','solutions.push_back(move(sol));singles++;limit=0;return').replace('solutions.push_back(move(s));','solutions.push_back(move(s));limit=0;return;')
header='''// Six-dimensional feasibility: all prohibitions exact; LP finds rounded duals or possible branches only.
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
'''
end='''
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
'''
Path('six_exact_lp.cpp').write_text(header+rec+end)
