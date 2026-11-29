// Hot-started LP as a search for integer duals only. Exact per-group maxima verify every deletion and exclusion.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using M=uint64_t;int pc(M x){return __builtin_popcountll(x);}struct Gr{int g,E;vector<int>d;};struct Pt{int e,cap,b;M s;};
struct Dual{vector<vector<int>>rows;vector<int>d;vector<vector<int>>col,tcol;vector<int>ids,typ;vector<int>keys;void*H=nullptr;int R,N,G;bool no=false;
 Dual(const vector<int>&cid,const vector<int>&ct,int T,const vector<M>&C,const Gr&gr,const vector<Pt>&P,int use){
  for(int z:cid)if(ct[z]>=0&&ct[z]<use){ids.push_back(z);typ.push_back(ct[z]);}N=ids.size();if(N==0){no=true;return;}G=use;tcol.resize(G);for(int j=0;j<N;j++)tcol[typ[j]].push_back(j);d=gr.d;
  rows.resize(63);for(int j=0;j<N;j++)for(M z=C[ids[j]];z;z&=z-1)rows[__builtin_ctzll(z)].push_back(j);
  // A nonzero restricted plane must be present in quantity sufficient to cover the recorded flat.
  const int h=25-gr.E;set<vector<int>> seen;
  for(auto& p:P){int room=p.cap-pc(gr.g&p.e);if(room<0){no=true;return;}if(room>4||room>=h)continue;
   vector<int>hit;for(int j=0;j<N;j++)if(C[ids[j]]&p.s)hit.push_back(j);
   if((int)hit.size()==N)continue;if(!seen.insert(hit).second)continue; // duplicate thresholds if any are harmless (a relaxation).
   rows.push_back(hit);d.push_back(h-room);
  }
  // Exact singleton excess<=3, total exceptional<=1, and per-surface harmonic costs.
  M ls1=0,ls2=0;int vi=0;for(int v=1;v<128;v++)if(pc(v)<=3){if(pc(v)==1)ls1|=M(1)<<vi;if(pc(v)==2)ls2|=M(1)<<vi;vi++;}
  vector<int>units;for(int j=0;j<N;j++){M u=C[ids[j]];int w=pc(u)+9*pc(u&ls1)+pc(u&ls2);if(w==60)units.push_back(j);}rows.push_back(units);d.push_back(h-1);
  for(M m=ls1;m;m&=m-1){int i=__builtin_ctzll(m),cap=h-gr.d[i]-3;if(cap>0){vector<int>neg;for(int j=0;j<N;j++)if(!(C[ids[j]]>>i&1))neg.push_back(j);rows.push_back(neg);d.push_back(cap);}}
  R=d.size();col.resize(N);for(int i=0;i<R;i++)for(auto j:rows[i])col[j].push_back(i);
  vector<double>co(R+G),lb(R+G,0),ub(R+G,1),rlo(N,-1e30),rup(N,0);for(int i=0;i<R;i++)co[i]=-d[i]-.0001*(1+i%4);
  for(int t=0;t<G;t++){ub[R+t]=R;co[R+t]=1.;keys.push_back(R+t);}
  vector<int>start,idx;vector<double>v;
  for(int i=0;i<R;i++){start.push_back(idx.size());for(int j:rows[i])idx.push_back(j),v.push_back(1);}
  for(int t=0;t<G;t++){start.push_back(idx.size());for(int j:tcol[t])idx.push_back(j),v.push_back(-1);}
  H=Highs_create();Highs_setBoolOptionValue(H,"output_flag",0);Highs_setStringOptionValue(H,"presolve","off");Highs_setIntOptionValue(H,"threads",1);Highs_setStringOptionValue(H,"solver","simplex");Highs_setIntOptionValue(H,"simplex_strategy",4);
  int rc=Highs_passLp(H,R+G,N,idx.size(),kHighsMatrixFormatColwise,kHighsObjSenseMinimize,0,co.data(),lb.data(),ub.data(),rlo.data(),rup.data(),start.data(),idx.data(),v.data());assert(rc==0);
 }
 ~Dual(){if(H)Highs_destroy(H);}
 bool solve(const vector<int>&counts,vector<vector<int>>&out){
  if(no)return false;
  vector<double>co(G),y(R+G);for(int j=0;j<G;j++){co[j]=counts[j]+1.e-7;if(counts[j]&&!tcol[j].size())return false;}
  Highs_changeColsCostBySet(H,G,keys.data(),co.data());Highs_run(H);Highs_getSolution(H,y.data(),nullptr,nullptr,nullptr);
  vector<long long>u(R);for(int r=0;r<R;r++)u[r]=isfinite(y[r])?max<long long>(0,min<long long>(10000000,llround(max(-10.,min(10.,y[r]))*1.e6))):0;
  long long need=inner_product(u.begin(),u.end(),d.begin(),0ll);vector<long long>score(N),mx(G,0);for(int j=0;j<N;j++)if(counts[typ[j]]){for(int i:col[j])score[j]+=u[i];mx[typ[j]]=max(mx[typ[j]],score[j]);}
  long long gap=-need;for(int t=0;t<G;t++)gap+=mx[t]*counts[t];if(gap<0)return false;out.resize(G);for(int j=0;j<N;j++)if(counts[typ[j]]&&mx[typ[j]]-score[j]<=gap)out[typ[j]].push_back(ids[j]);return true;
 }
};

struct Group{int t,q;vector<int>ids;};struct Case{int g,o;vector<Group>grp;};
int main(int ac,char**av){int shard=atoi(av[3]),mod=atoi(av[4]);vector<M>C;M m;{ifstream f("nonedge.bin",ios::binary);while(f.read((char*)&m,8))C.push_back(m);}
 vector<Pt>P;{ifstream f("six10.parts");Pt p;while(f>>p.e>>p.s>>p.cap>>p.b)P.push_back(p);}vector<Gr>GS;{ifstream f("six10.graphs");int i,o,n;Gr g;while(f>>i>>g.g>>g.E>>o>>n){g.d.resize(63);for(int&v:g.d)f>>v;GS.push_back(g);}}
 map<int,vector<Case>>all;{ifstream f(av[1]);int g,o,n;while(f>>g>>o>>n){Case ca{g,o};for(int i=0;i<n;i++){int t,q,s;f>>t>>q>>s;ca.grp.push_back({t,q,vector<int>(s)});}for(auto&x:ca.grp)for(int&j:x.ids)f>>j;if(g%mod==shard)all[g].push_back(move(ca));}}
 ofstream out(av[2]);long long total=0,pass=0,cc0=0,cc1=0;for(auto&[g,cs]:all){int keep=0;vector<int>ct(C.size(),-1),cid;for(auto&ca:cs)for(auto&x:ca.grp)for(int j:x.ids)if(ct[j]<0)ct[j]=x.t,cid.push_back(j);else assert(ct[j]==x.t);Dual d(cid,ct,40,C,GS[g],P,40);for(auto&ca:cs){total++;vector<int>nx(40);for(auto&x:ca.grp)nx[x.t]=x.q,cc0+=x.ids.size();vector<vector<int>>fil;if(!d.solve(nx,fil))continue;bool good=true;for(auto&x:ca.grp){auto &t=fil[x.t];sort(t.begin(),t.end());x.ids.erase(remove_if(x.ids.begin(),x.ids.end(),[&](int id){return !binary_search(t.begin(),t.end(),id);}),x.ids.end());if(x.ids.empty())good=false;}if(!good)continue;pass++;keep++;out<<g<<' '<<ca.o<<' '<<ca.grp.size();for(auto&x:ca.grp){cc1+=x.ids.size();out<<' '<<x.t<<' '<<x.q<<' '<<x.ids.size();}for(auto&x:ca.grp)for(auto j:x.ids)out<<' '<<j;out<<'\n';}out.flush();cout<<g<<" from "<<cs.size()<<" kept "<<keep<<endl;}cout<<"TOTAL "<<total<<" -> "<<pass<<" candidate cells "<<cc0<<" -> "<<cc1<<endl;}
