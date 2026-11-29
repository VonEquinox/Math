#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U s){return __builtin_popcountll(s);}
struct CNF{int n=0;vector<vector<int>>C;int fresh(){return ++n;}void unit(int a){C.push_back({a});}
 vector<int>combine(const vector<int>&a,const vector<int>&b,int cap){int n1=a.size(),n2=b.size(),r=min(cap,n1+n2);if(!n1)return b;if(!n2)return a;vector<int>c(r);
  for(int&i:c)i=fresh();
  for(int i=0;i<=n1;i++)for(int j=0;j<=n2;j++){int l=i+j;if(l>0&&l<=r){if(i&&j)C.push_back({-a[i-1],-b[j-1],c[l-1]});else C.push_back({-(i?a[i-1]:b[j-1]),c[l-1]});}
   if(l<r){vector<int>c0={-c[l]};if(i<n1)c0.push_back(a[i]);if(j<n2)c0.push_back(b[j]);C.push_back(c0);}}
  return c;}
 vector<int>build(const vector<vector<int>>&a,int i,int j,int cap){if(i==j)return {};if(i+1==j){return vector<int>(a[i].begin(),a[i].begin()+min<int>(cap,a[i].size()));}int m=(i+j)/2;return combine(build(a,i,m,cap),build(a,m,j,cap),cap);}
 void card(const vector<vector<int>>&sets,int lo,int hi){int N=0;for(auto&a:sets)N+=a.size();if(lo>N||hi<0){C.push_back({});return;}
  int cap=max(lo,(hi<N?hi+1:0));if(!cap)return;auto c=build(sets,0,sets.size(),cap);if(lo)unit(c[lo-1]);if(hi<N)unit(-c[hi]);}
 void dump(string fn){ofstream o(fn);o<<"p cnf "<<n<<" "<<C.size()<<'\n';for(auto&c:C){for(int a:c)o<<a<<' ';o<<"0\n";}}
};
int main(int ac,char**av){int K=atoi(av[1]),M=atoi(av[2]),goal=atoi(av[5]);string base=av[3],p=av[4];int delta=60*M-147*K;
 vector<U>all;{ifstream f("nonedge.bin",ios::binary);U z;while(f.read((char*)&z,8))all.push_back(z);}assert(all.size()==223538);vector<int>vs,es;for(int i=1;i<128;i++)if(pc(i)<=3)vs.push_back(i);for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)es.push_back(1<<i|1<<j);
 int g=0,ell=0;vector<int>d(63);{ifstream f(base+".graphs");int i,e,o,n;while(f>>i>>g>>e>>o>>n){for(int&v:d)f>>v;if(i==goal){ell=M-e;break;}}assert(ell>0);}
 vector<array<U,4>> parts;{ifstream f(base+".parts");int se,c,b;U reach;while(f>>se>>reach>>c>>b)parts.push_back({(U)se,reach,(U)c,(U)b});}
 ifstream is(p);int id,ct;vector<int>ids;while(is>>id>>ct){ids.resize(ct);for(int&v:ids)is>>v;if(id==goal)break;}assert(id==goal);
 vector<int>def,ub;U layers[4]={};for(int i=0;i<63;i++)layers[pc(vs[i])]|=1ull<<i;
 CNF F;vector<vector<int>>vars;for(int x:ids){U a=all[x];int w=10*pc(a&layers[1])+2*pc(a&layers[2])+pc(a&layers[3]);int cost=60-w,b=ell;if(cost)b=min(b,delta/cost);
  for(int i=0;i<63;i++)if(!(a>>i&1))b=min(b,ell-d[i]);for(auto [e,r,cap,nb]:parts)if(!(a&r))b=min(b,(int)cap-pc(e&g));
  def.push_back(cost);ub.push_back(b);vars.emplace_back();for(int t=0;t<b;t++){vars.back().push_back(F.fresh());if(t)F.C.push_back({-vars.back()[t],vars.back()[t-1]});}}
 F.card(vars,ell,ell);
 for(int i=0;i<63;i++){vector<vector<int>>yes,no;int fixed=0;for(int q=g;q;q&=q-1)fixed+=pc(es[__builtin_ctz(q)]&vs[i])==1;
  for(int j=0;j<ct;j++)(all[ids[j]]>>i&1?yes:no).push_back(vars[j]);
  int upper=K-fixed+delta/(pc(vs[i])==1?10:pc(vs[i])==2?2:1);
  F.card(yes,d[i],min(ell,upper));F.card(no,max(0,ell-upper),ell-d[i]);}
 for(auto [e,r,cap,nb]:parts){int room=(int)cap-pc(e&g);if(room<=0||room>2)continue;vector<vector<int>>v;for(int j=0;j<ct;j++)if(!(all[ids[j]]&r))v.push_back(vars[j]);F.card(v,0,room);}
 // k=8: at most two nonunit copies; any two cost-12 unless all unit.
 vector<vector<int>>bad;for(int j=0;j<ct;j++)if(def[j])bad.push_back(vars[j]);F.card(bad,0,delta/12);
 if(delta==24)for(int i=0;i<ct;i++)if(def[i]>12&&vars[i].size())for(int j=0;j<ct;j++)if(j!=i&&def[j]&&vars[j].size())F.C.push_back({-vars[i][0],-vars[j][0]});
 F.dump(av[6]);ofstream mapf(string(av[6])+".map");for(int i=0;i<ct;i++){mapf<<ids[i];for(int x:vars[i])mapf<<" "<<x;mapf<<"\n";}cerr<<"graph "<<goal<<" cols "<<ct<<" vars "<<F.n<<" clauses "<<F.C.size()<<endl;
}
