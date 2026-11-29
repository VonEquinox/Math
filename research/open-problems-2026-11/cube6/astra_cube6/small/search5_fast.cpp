// Exact integer cover enumeration with fixed cut-edge multigraph in Q^5.
// Static weights are optional nonnegative integers (no weight is assumed valid
// for all columns; its maximum is explicitly recomputed on the surviving set).
#include <bits/stdc++.h>
using namespace std;using U=uint32_t;using Z=array<int,31>;int k,M;
int cnt(U m){return __builtin_popcount(m);}vector<U>H;vector<int>cutv;vector<U>cut;
struct Part{int edge,cap;U reach;};vector<Part> panels;
vector<vector<int>> fails;
void initParts(){int t[6]={};auto rec=[&](auto&&self,int i,int n)->void{
 if(i==6){if(n<2||n>5)return;U mask=0;for(int x=1;x<32;x++){bool ok=true;for(int a=0;a<6;a++)for(int b=0;b<a;b++)if(t[a]==t[b] && ((x>>a^x>>b)&1))ok=false;if(ok)mask|=1u<<(x-1);}
  int ei=0;for(int j=0;j<15;j++){int e=cutv[j],a=__builtin_ctz(e),b=__builtin_ctz(e&(e-1));if(t[a]==t[b])ei|=1<<j;}
  int nlow=n==2?k:n==3?(3*k+1)/2:n==4?(11*k+5)/6:(25*k+11)/12;
  panels.push_back({ei,M-nlow,mask});return;}
 for(int a=0;a<=n;a++){t[i]=a;self(self,i+1,max(a+1,n));}
 };rec(rec,1,1);
 fails.resize(H.size());for(int j=0;j<(int)H.size();j++)for(int b=0;b<(int)panels.size();b++)if(!(H[j]&panels[b].reach))fails[j].push_back(b);
}
struct Weight{Z y;vector<int> score;Weight(const Z&v):y(v){for(U m:H){int w=0;for(;m;m&=m-1)w+=y[__builtin_ctz(m)];score.push_back(w);}}};
vector<Z> rootWeight;vector<Weight> Wfix;
void initWeights(){Z h{};for(int x=1;x<32;x++){int m=cnt(x);h[x-1]=(m==1||m==5?12:m==2||m==4?3:2);}Wfix.emplace_back(h);
 // Further symmetric layer weights and low cut inequalities
 for(auto co:{array<int,3>{1,1,1},array<int,3>{2,1,2},array<int,3>{5,1,3},array<int,3>{2,0,1},array<int,3>{1,0,0},array<int,3>{0,1,1}})
 {for(int x=1;x<32;x++){int m=min(cnt(x),6-cnt(x));h[x-1]=co[m-1];}Wfix.emplace_back(h);}
}
struct Solver{
 long long nodes=0,leaves=0;vector<vector<U>> sols;vector<Weight> roots;vector<int> mul;vector<int>sl;vector<int>selected;
 U layers(const Z&d,int level){U a=0;for(int i=0;i<31;i++)if(d[i]>=level)a|=1u<<i;return a;}
 bool bound(vector<int>&idx,const vector<int>&sc,int budget,int rhs){
  int mx=0;for(int j:idx)mx=max(mx,sc[j]);if(mx*budget<rhs){idx.clear();return false;}int lo=rhs-(budget-1)*mx;if(lo>0)idx.erase(remove_if(idx.begin(),idx.end(),[&](int j){return sc[j]<lo;}),idx.end());return !idx.empty();
 }
 void search(vector<int> idx,const Z&d,int budget){
  ++nodes;int nd=accumulate(d.begin(),d.end(),0),mxD=*max_element(d.begin(),d.end());
  if(!nd){assert(!budget);vector<U>s;for(int j:selected)s.push_back(H[j]);sort(s.begin(),s.end());sols.push_back(s);return;}
  if(idx.empty()||mxD>budget)return;
  U active=layers(d,1),critical=layers(d,budget);
  if(critical)idx.erase(remove_if(idx.begin(),idx.end(),[&](int j){return (H[j]&critical)!=critical;}),idx.end());
  // A projection whose disappearance quota was used up cannot lose another plane.
  if(!selected.empty()){
   int j=selected.back();for(int q:fails[j])if(sl[q]==0){U reach=panels[q].reach;
    idx.erase(remove_if(idx.begin(),idx.end(),[&](int a){return !(H[a]&reach);}),idx.end());}
  }
  if(idx.empty())return;
  if(budget==1){assert(mxD==1);for(int j:idx)if((H[j]&active)==active){vector<U> s={H[j]};for(int a:selected)s.push_back(H[a]);sort(s.begin(),s.end());sols.push_back(s);}return;}
  vector<U> lay;for(int l=1;l<=mxD;l++)lay.push_back(layers(d,l));
  for(int it=0;it<4;it++){
   int n0=idx.size(); // Positive residual-point incidence upper bounds, incl. threshold layers
   for(U u:lay){
    int rhs=0;for(U z=u;z;z&=z-1)rhs+=d[__builtin_ctz(z)];
    int ma=0;for(int j:idx)ma=max(ma,cnt(H[j]&u));if(budget*ma<rhs)return;int low=rhs-(budget-1)*ma;
    if(low>0)idx.erase(remove_if(idx.begin(),idx.end(),[&](int j){return cnt(H[j]&u)<low;}),idx.end());if(idx.empty())return;
   }
   // Fixed and learned integer dual inequalities with explicit per-state column maximum.
   for(auto* ws:{&roots,&Wfix})for(auto&w:*ws){int rhs=inner_product(d.begin(),d.end(),w.y.begin(),0);if(!bound(idx,w.score,budget,rhs))return;}
   if(idx.size()==n0)break;
  }
  // Compute counts at active rows; branch at minimum opportunity per unit.
  int count[31]={};for(int j:idx)for(U v=H[j]&active;v;v&=v-1)count[__builtin_ctz(v)]++;
  int row=-1;for(int i=0;i<31;i++)if(d[i]){if(!count[i])return;if(row<0||count[i]*d[row]<count[row]*d[i])row=i;}
  U b=1u<<row;vector<int>hit;for(int j:idx)if(H[j]&b)hit.push_back(j);
  sort(hit.begin(),hit.end(),[&](int a,int b){int aa=0,bb=0;for(U m:lay){aa+=cnt(H[a]&m);bb+=cnt(H[b]&m);}return aa!=bb?aa>bb:a<b;});
  // Removing earlier row hitters is exhaustive and disjoint. The current one may repeat.
  vector<char> ban(H.size());for(int j:hit){vector<int> sub;for(int v:idx)if(!ban[v])sub.push_back(v);
   Z dd=d;for(U v=H[j]&active;v;v&=v-1)dd[__builtin_ctz(v)]--;bool ok=true;for(int q:fails[j]){sl[q]--;if(sl[q]<0)ok=false;}
   if(ok){selected.push_back(j);search(move(sub),dd,budget-1);selected.pop_back();}
   for(int q:fails[j])sl[q]++;ban[j]=1;
  }
 }
 void start(const vector<int>&g,const Z&rootw){
  mul=g;roots.emplace_back(rootw);if(*max_element(rootw.begin(),rootw.end())>100001||*min_element(rootw.begin(),rootw.end())<0)abort(); // rhs,capacity < 31*100001*25 < 2^31
  Z d;d.fill(k);int E=0;for(int i=0;i<15;i++){E+=g[i];for(U m=cut[i];m;m&=m-1)d[__builtin_ctz(m)]-=g[i];}for(int&x:d)x=max(0,x);
  vector<int>idx;for(int j=0;j<(int)H.size();j++)if(60-Wfix[0].score[j]<=60*M-137*k)idx.push_back(j);
  for(int i=0;i<(int)panels.size();i++){auto p=panels[i];int v=p.cap;for(int z=p.edge;z;z&=z-1)v-=g[__builtin_ctz(z)];assert(v>=0);sl.push_back(v);
   if(!v)idx.erase(remove_if(idx.begin(),idx.end(),[&](int j){return !(H[j]&p.reach);}),idx.end());
  }
  search(move(idx),d,M-E);
 }
};
int main(int ac,char**av){if(ac<7)return 2;k=atoi(av[1]);M=atoi(av[2]);int lo=atoi(av[3]),hi=atoi(av[4]);string src=av[5],out=av[6];ifstream fs(src+"/masks5.txt");U z;while(fs>>z)if(cnt(z)<16)H.push_back(z);assert(H.size()==2614);for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){int e=(1<<i)|(1<<j);cutv.push_back(e);U m=0;for(int x=1;x<32;x++)if(cnt(x&e)==1)m|=1u<<(x-1);cut.push_back(m);}
 initParts();initWeights();ifstream gf(src+"/mg-"+to_string(k)+"-"+to_string(M)+".txt");ifstream pf(src+"/ports-"+to_string(k)+"-"+to_string(M)+".txt");int id,E;Z y;ofstream outS(out);long long totalN=0,totalS=0;int countG=0;
 while(gf>>id>>E){vector<int>g(15);for(int&x:g)gf>>x;int pid;if(!(pf>>pid)){cerr<<"ports incomplete"<<endl;return 3;}assert(pid==id);for(int&x:y)pf>>x;if(id<lo||id>=hi)continue;
  Solver solver;solver.start(g,y);for(auto s:solver.sols){outS<<id;for(int i=0;i<15;i++)for(int v=0;v<g[i];v++)s.push_back(cut[i]);sort(s.begin(),s.end());for(auto h:s)outS<<' '<<h;outS<<'\n';}outS.flush();totalN+=solver.nodes;totalS+=solver.sols.size();countG++;
  cout<<id<<" nodes "<<solver.nodes<<" solutions "<<solver.sols.size()<<endl;
 }cout<<"TOTAL "<<countG<<" nodes "<<totalN<<" solutions "<<totalS<<endl;
}
