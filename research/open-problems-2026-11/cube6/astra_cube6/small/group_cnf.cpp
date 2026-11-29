// Extension of astra_max_plane/k10/slot_sat.cpp by that collaborator. Generalized independent slot-CNF exact check. Repeated choices inside a type are sorted, not disallowed.
// Signed capacities optional; SAT models are checked back on original 63 rows. Conflict cutoff never proves UNSAT.
#include <bits/stdc++.h>
#include "cadical.hpp"
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
struct X{
 CaDiCaL::Solver solver;int n=0;long long nc=0;
 X(){solver.set("quiet",1);}int var(){return ++n;}
 void cl(vector<int>v){for(int x:v)solver.add(x);solver.add(0);nc++;}
 void eqor(int y,int a,int b){cl({-a,y});cl({-b,y});cl({a,b,-y});}
 // Full sorting totalizer, small numbers of slots.
 vector<int> tot(vector<int>leaves){if(leaves.size()<=1)return leaves;int n1=leaves.size()/2;vector<int>L(leaves.begin(),leaves.begin()+n1),R(leaves.begin()+n1,leaves.end());L=tot(L);R=tot(R);vector<int>z(L.size()+R.size());for(int&v:z)v=var();
 for(int i=0;i<=(int)L.size();i++)for(int j=0;j<=(int)R.size();j++){int k=i+j;if(k){vector<int>c={z[k-1]};if(i)c.push_back(-L[i-1]);if(j)c.push_back(-R[j-1]);cl(c);}if(k<(int)z.size()){vector<int>c={-z[k]};if(i<(int)L.size())c.push_back(L[i]);if(j<(int)R.size())c.push_back(R[j]);cl(c);}}return z;}
 void box(vector<int>z,int l,int u){if(l>(int)z.size()||u<0||l>u){cl({});return;}if(l<=0&&u>=(int)z.size())return;z=tot(z);if(l>0)cl({z[l-1]});if(u<(int)z.size())cl({-z[u]});}
 // At most one encoded as prefix-or. Also usable to compare sorted slots. 
 vector<int>choice(const vector<int>&xs){cl(xs);vector<int>p;for(int x:xs){if(p.empty()){p.push_back(x);continue;}cl({-p.back(),-x});int v=var();eqor(v,p.back(),x);p.push_back(v);}return p;}
};
struct Slot{vector<int>id,z,p;};vector<U>cols,layer(4);vector<int>rankv;struct Pt{int E,cap,b;U row;};vector<Pt>pt;struct Gr{int g,E;vector<int>d;};vector<Gr>graph;
int main(int ac,char**av){if(ac<6)return 2;string dir=av[1],inp=av[2],prefix=av[5];int limit=atoi(av[3]),maxn=atoi(av[4]);ifstream ff(dir+"/nonedge.bin",ios::binary);U m;while(ff.read((char*)&m,8))cols.push_back(m);
 for(int s=1;s<128;s++)if(pc(s)<=3){layer[pc(s)]|=1ull<<rankv.size();rankv.push_back(pc(s));}ifstream fp(dir+"/"+prefix+".parts");Pt p;while(fp>>p.E>>p.row>>p.cap>>p.b)pt.push_back(p);ifstream fg(dir+"/"+prefix+".graphs");Gr a;int id,o,n;while(fg>>id>>a.g>>a.E>>o>>n){a.d.resize(63);for(int&i:a.d)fg>>i;graph.push_back(a);}
 ifstream ii(inp),extra;if(ac>6)extra.open(av[6]);int gid,typ,num;int ns=0;while(ii>>gid>>typ>>num){vector<int>t(num),ct(num),len(num);for(int j=0;j<num;j++)ii>>t[j]>>ct[j]>>len[j];vector<vector<int>>gr(num);for(int z=0;z<num;z++){gr[z].resize(len[z]);for(int&j:gr[z])ii>>j;}
 if(ns++>=maxn)break;X f;vector<Slot>ss;auto G=graph[gid];map<vector<int>,int>Q;vector<int>ex(4);for(int j=0;j<63;j++)ex[rankv[j]]-=G.d[j];
 for(int g=0;g<num;g++){for(int l=1;l<=3;l++)ex[l]+=ct[g]*pc(cols[gr[g][0]]&layer[l]);for(int r=0;r<ct[g];r++){Slot s;s.id=gr[g];for(int j:s.id)s.z.push_back(f.var());s.p=f.choice(s.z);
  if(r)for(int k=0;k<(int)s.id.size()-1;k++)f.cl({-s.p[k],ss.back().p[k]});ss.push_back(move(s));}}
 auto subset=[&](const Slot&s,U set,bool checkbit,int bit){vector<int>yes,no;for(int j=0;j<(int)s.id.size();j++){bool b=checkbit?(cols[s.id[j]]>>bit&1):(bool)(set&cols[s.id[j]]);(b?yes:no).push_back(s.z[j]);}
  if(yes.empty())return -1;if(no.empty())return -2;auto it=Q.find(yes);if(it!=Q.end())return it->second;int hit=f.var();Q[yes]=hit;
  for(int x:yes)f.cl({-x,hit});for(int x:no)f.cl({-x,-hit});return hit;};
 auto row=[&](U z,bool point,int bit,int l,int u){vector<int>h;for(auto&s:ss){int q=subset(s,z,point,bit);if(q==-2){l--;u--;}if(q>0)h.push_back(q);}f.box(h,l,u);};
 for(int j=0;j<63;j++)row(0,1,j,G.d[j],G.d[j]+ex[rankv[j]]);
 for(auto&p:pt){int room=p.cap-pc(G.g&p.E);if(room>=0&&room<=2)row(p.row,0,0,ss.size()-room,ss.size());}
 if(extra.is_open()){
  int ge,op,nr;assert(extra>>ge>>op>>nr);assert(ge==gid&&op==typ);
  if(nr<0)f.cl({});
  for(int q=0;q<nr;q++){unsigned mask;int n;extra>>mask>>n;set<int>selected;while(n--){int j;extra>>j;selected.insert(j);}vector<int>atoms;int fixed=0;
   for(auto&s:ss){vector<int>yes,no;for(int j=0;j<(int)s.id.size();j++)(selected.count(s.id[j])?yes:no).push_back(s.z[j]);
    if(yes.empty())continue;if(no.empty()){fixed++;continue;}auto it=Q.find(yes);int u;if(it!=Q.end())u=it->second;
    else{u=f.var();Q.emplace(yes,u);for(int x:yes)f.cl({-x,u});for(int x:no)f.cl({-x,-u});}atoms.push_back(u);}
   int mm=atoms.size();unsigned ap=(mask>>fixed)&((1u<<(mm+1))-1);if(!ap){f.cl({});continue;}if(ap==((1u<<(mm+1))-1))continue;
   auto tot=f.tot(atoms);for(int k=0;k<=mm;k++)if(!(ap>>k&1)){vector<int>c;if(k)c.push_back(-tot[k-1]);if(k<mm)c.push_back(tot[k]);f.cl(c);}
  }}
 if(limit>=0)f.solver.limit("conflicts",limit);int res=f.solver.solve();cout<<gid<<" opt "<<typ<<" variables "<<f.n<<" clauses "<<f.nc<<" result "<<res<<endl;
 if(res==10){vector<int>pick;for(auto&s:ss)for(int j=0;j<(int)s.id.size();j++)if(f.solver.val(s.z[j])>0)pick.push_back(s.id[j]);assert(pick.size()==ss.size());for(int v=0;v<63;v++){int h=0;for(auto j:pick)h+=cols[j]>>v&1;assert(h>=G.d[v]);}cout<<"WITNESS: graph "<<G.g<<" noncuts";for(int j:pick)cout<<' '<<j;cout<<endl;return 0;}
 }
}
