// Exact search on necessary conditions for a rank-seven obstruction.
// P,Q<=13, observation count<=35. No SAT library, floating point, or timeout.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std; using U=uint64_t;
int pop(U x){return __builtin_popcountll(x);} int bit(U x){return __builtin_ctzll(x);}
struct DS{int p[64],b[64]={};DS(){for(int i=0;i<64;i++)p[i]=i;}
pair<int,int> find(int i){int v=0;while(p[i]!=i){v^=b[i];i=p[i];}return {i,v};}
bool neg(int a,int c){auto [x,i]=find(a);auto [y,j]=find(c);if(x==y)return (i^j)==1;p[x]=y;b[x]=1^i^j;return true;}};
struct Term{U a=0,b=0;bool valid() const{return !(a&b);}};
struct Cand{Term pos;vector<vector<Term>> reasons;};
bool live(Term t,U a,U b){return !(t.a&b)&&!(t.b&a);}
int main(int argc,char**argv){
 if(argc!=3 && (argc!=4 || string(argv[3])!="--low-positive"))return 2;
 const bool lowPositive=argc==4;
 int P=atoi(argv[1]),Q=atoi(argv[2]),r=7;string line;long long shapes=0,nodes=0,complete=0,raw=0,terminal=0;
 while(getline(cin,line)){if(line.empty())continue;shapes++;int M[16][16],rows[16]={},cols[16]={},E=0;fill(&M[0][0],&M[0][0]+256,-1);
  istringstream in(line);for(int j=0;j<Q;j++){in>>cols[j];for(int i=0;i<P;i++)if(cols[j]>>i&1){M[i][j]=E++;rows[i]|=1<<j;}}
  DS ds;bool allowed=true;
  for(int i=0;i<P;i++)for(int h=0;h<i;h++){int v=rows[i]&rows[h];assert(v);if(pop(v)==1)allowed&=ds.neg(M[i][bit(v)],M[h][bit(v)]);}
  for(int j=0;j<Q;j++)for(int k=0;k<j;k++){int v=cols[j]&cols[k];assert(v);if(pop(v)==1)allowed&=ds.neg(M[bit(v)][j],M[bit(v)][k]);}
  if(!allowed)continue;
  int var[64],pol[64],id[64];fill(id,id+64,-1);int n=0;for(int e=0;e<E;e++){auto [k,f]=ds.find(e);if(id[k]<0)id[k]=n++;var[e]=id[k];pol[e]=f;}
  U all=(1ULL<<n)-1;raw+=1ULL<<n;
  auto add=[&](Term&t,int e,int value){assert(e>=0);if(value^pol[e])t.a|=1ULL<<var[e];else t.b|=1ULL<<var[e];};
  vector<Term> merge;vector<vector<Term>> pivot;vector<vector<Cand>> special;
  for(int flip=0;flip<2;flip++){
   int A=flip?Q:P,B=flip?P:Q;int* RR=flip?cols:rows;
   auto at=[&](int a,int b){return flip?M[b][a]:M[a][b];};
   for(int i=0;i<A;i++)for(int h=0;h<i;h++){
    int ps=RR[i]&RR[h];if(pop(ps)<2)continue;for(int l=-1;l<B;l++){if(l>=0&&!(ps>>l&1))continue;Term t;
      for(int k=0;k<B;k++)if(ps>>k&1){add(t,at(i,k),k==l);add(t,at(h,k),k==l);}if(t.valid())merge.push_back(t);}}
   if(A==8)for(int i=0;i<A;i++){vector<Cand> vv;
    for(int j=0;j<B;j++)if(at(i,j)>=0){Cand c;add(c.pos,at(i,j),1);bool viable=true;
     for(int h=0;h<A;h++)if(h!=i && at(h,j)<0){vector<Term> rs;
      for(int k=0;k<B;k++)if(at(i,k)>=0&&at(h,k)>=0){Term t;add(t,at(i,k),0);add(t,at(h,k),1);if(t.valid())rs.push_back(t);}
      if(rs.empty()){viable=false;break;}c.reasons.push_back(rs);}
     if(viable)vv.push_back(c);
    }special.push_back(vv);}
  }
  for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(M[i][j]<0 && E-pop(rows[i])-pop(cols[j])<=27){
   vector<Term> ts;for(int h=0;h<P;h++)if(M[h][j]>=0)for(int k=0;k<Q;k++)if(M[i][k]>=0&&M[h][k]>=0){Term t;add(t,M[h][j],1);add(t,M[i][k],1);add(t,M[h][k],0);if(t.valid())ts.push_back(t);}pivot.push_back(ts);}
  vector<int> score(n,0);auto bump=[&](Term t,int w){for(U z=t.a|t.b;z;z&=z-1)score[bit(z)]+=w;};
  for(Term t:merge)bump(t,4);for(auto&ts:pivot)for(Term t:ts)bump(t,4);for(auto&vs:special)for(auto&c:vs){bump(c.pos,1);for(auto&ts:c.reasons)for(Term t:ts)bump(t,1);}
  vector<int> ord(n);for(int i=0;i<n;i++)ord[i]=i;sort(ord.begin(),ord.end(),[&](int a,int b){return score[a]>score[b];});
  auto dfs=[&](auto&&f,U a,U b)->void{
   nodes++;while(true){U fa=0,fb=0,assigned=a|b;
    for(Term t:merge)if(live(t,a,b)){U d=(t.a|t.b)&~assigned;if(!d)return;
       if(!(d&(d-1))){fa|=t.b&d;fb|=t.a&d;}}
    for(auto&ts:pivot){U ca=all,cb=all;bool any=false;
     for(Term t:ts)if(live(t,a,b)){any=true;ca&=t.a;cb&=t.b;if(!((ca|cb)&~assigned))break;}
     if(!any)return;fa|=ca;fb|=cb;}
    for(auto&vs:special){U ua=all,ub=all;bool any=false;
     for(auto&c:vs)if(live(c.pos,a,b)){U ca=c.pos.a,cb=c.pos.b;bool poss=true;
       for(auto&ts:c.reasons){bool has=false;U aa=all,bb=all;for(Term t:ts)if(live(t,a,b)){has=true;aa&=t.a;bb&=t.b;if(!((aa|bb)&~assigned))break;}
         if(!has){poss=false;break;}ca|=aa;cb|=bb;}
       if(!poss||(ca&cb)||!live({ca,cb},a,b))continue;any=true;ua&=ca;ub&=cb;if(!((ua|ub)&~assigned))break;}
     if(!any)return;fa|=ua;fb|=ub;}
    if((fa&fb)||(a&fb)||(b&fa))return;
    if(!((fa|fb)&~assigned))break;a|=fa;b|=fb;
   }
   U rem=all&~(a|b);if(!rem){
    complete++;U pos=0;for(int e=0;e<E;e++)if(((a>>var[e])&1)^pol[e])pos|=1ULL<<e;
    // The two output streams partition all complete assignments by sign count.
    if((pop(pos)<=14)!=lowPositive)return;
    terminal++;cout<<line<<" : "<<pos<<"\n";return;
   }
   int j=0;while(!(rem>>ord[j]&1))++j;U x=1ULL<<ord[j];f(f,a|x,b);f(f,a,b|x);
  };dfs(dfs,0,0);
 }
 cerr<<"shapes "<<shapes<<" xor-signs "<<raw<<" tree nodes "<<nodes<<" propagated complete "<<complete<<" terminal "<<terminal<<"\n";
}
