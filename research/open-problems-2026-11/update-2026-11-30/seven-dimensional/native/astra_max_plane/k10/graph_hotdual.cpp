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
  vector<long long>u(R);for(int r=0;r<R;r++)u[r]=isfinite(y[r])?max<long long>(0,min<long long>(10000000,llround(y[r]*1.e6))):0;
  long long need=inner_product(u.begin(),u.end(),d.begin(),0ll);vector<long long>score(N),mx(G,0);for(int j=0;j<N;j++)if(counts[typ[j]]){for(int i:col[j])score[j]+=u[i];mx[typ[j]]=max(mx[typ[j]],score[j]);}
  long long gap=-need;for(int t=0;t<G;t++)gap+=mx[t]*counts[t];if(gap<0)return false;out.resize(G);for(int j=0;j<N;j++)if(counts[typ[j]]&&mx[typ[j]]-score[j]<=gap)out[typ[j]].push_back(ids[j]);return true;
 }
};
int main(int ac,char**av){if(ac<7)return 2;string dir=av[1],pre=av[4];int mode=atoi(av[5]),shard=atoi(av[6]),mod=ac>7?atoi(av[7]):1;
 M lay[4]={};int v=0;for(int s=1;s<128;s++)if(pc(s)<=3)lay[pc(s)]|=1ull<<v++;vector<M>C;M m;ifstream ff(dir+"/nonedge.bin",ios::binary);while(ff.read((char*)&m,8))C.push_back(m);ifstream tf(av[2]);int T,q;tf>>T;
 map<array<int,3>,int>mp;for(int t=0;t<T;t++){array<int,3>a;for(int&i:a)tf>>i;mp[a]=t;}vector<int>ct(C.size(),-1);for(int j=0;j<(int)C.size();j++){array<int,3>a;for(int i=0;i<3;i++)a[i]=pc(C[j]&lay[i+1]);if(!mp.count(a))continue;int cost=60-10*a[0]-2*a[1]-a[2];if(cost>(mode==3?30:18)||mode==0&&cost)continue;ct[j]=mp[a];}
 vector<vector<vector<int>>>opt(22);tf>>q;for(int i=0;i<q;i++){int e,o,g;tf>>e>>o>>g;vector<int>x(T);for(int j=0;j<g;j++){int k;tf>>k;tf>>x[k];}assert((int)opt[e].size()==o);opt[e].push_back(x);}
 vector<Pt>P;{ifstream ff(dir+"/six10.parts");Pt p;while(ff>>p.e>>p.s>>p.cap>>p.b)P.push_back(p);}vector<Gr>GS;{ifstream ff(dir+"/six10.graphs");int i,o,n;Gr g;while(ff>>i>>g.g>>g.E>>o>>n){g.d.resize(63);for(int&v:g.d)ff>>v;GS.push_back(g);}}
 ifstream pp(av[3]);map<int,vector<int>>ops;int i,o;while(pp>>i>>o)ops[i].push_back(o);const int use=mode==0?6:T;
 ifstream cf(dir+"/coarse.in");ofstream fo(pre+".in"),log(pre+".log");int nall=0,remaining=0;while(cf>>i>>q){vector<int>ids(q);for(int&v:ids)cf>>v;if(i%mod!=shard||!ops.count(i))continue;Dual d(ids,ct,T,C,GS[i],P,use);int keep=0;for(int o:ops[i]){nall++;auto&cnt=opt[GS[i].E][o];vector<vector<int>>gg;if(!d.solve(cnt,gg))continue;int ng=count_if(cnt.begin(),cnt.end(),[](int x){return x!=0;});fo<<i<<' '<<o<<' '<<ng;for(int t=0;t<use;t++)if(cnt[t])fo<<' '<<t<<' '<<cnt[t]<<' '<<gg[t].size();for(auto&v:gg)for(auto s:v)fo<<' '<<s;fo<<'\n';keep++;remaining++;}log<<i<<" from "<<ops[i].size()<<" keep "<<keep<<endl;fo.flush();}
 cout<<"mode "<<mode<<" shard "<<shard<<" total "<<nall<<" remaining "<<remaining<<endl;
}
