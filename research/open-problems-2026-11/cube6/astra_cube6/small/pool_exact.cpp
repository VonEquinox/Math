// Warm-starting a common dual LP over all type profiles in one cut graph.
// HiGHS directions are not themselves proofs; recompute every exclusion in integers.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using U=uint64_t;using I=long long;int pc(U x){return __builtin_popcountll(x);}
struct Pr{vector<pair<int,int>> c;};struct Gr{int g,E;vector<int>ids,d;};
int main(int ac,char**av){int K=atoi(av[1]),cap=atoi(av[2]);string pre="six"+to_string(K);int M=K==7?18:K==8?20:25;vector<Gr>G;{ifstream f(pre+".graphs");int id,g,e,ord,n;while(f>>id>>g>>e>>ord>>n){Gr a{g,e,{},{}};a.d.resize(63);for(auto&d:a.d)f>>d;G.push_back(a);}}
 vector<U> ar,vl;U layer[4]{};for(int s=1;s<128;s++)if(pc(s)<=3){layer[pc(s)]|=1ull<<vl.size();vl.push_back(s);}vector<array<int,3>>typ;map<array<int,3>,int>itp;map<int,vector<Pr>>pfs;int T;ifstream tp("types-"+to_string(K)+".txt");tp>>T;for(int t=0;t<T;t++){array<int,3>c;for(int&a:c)tp>>a;itp[c]=t;}
 int e,oi,n;while(tp>>e>>oi>>n){Pr p;for(int i=0;i<n;i++){int t,c;tp>>t>>c;p.c.emplace_back(t,c);}if(oi!=pfs[e].size())abort();pfs[e].push_back(p);}
 vector<int> ct;{ifstream f("nonedge.bin",ios::binary);U v;while(f.read((char*)&v,8)){ar.push_back(v);array<int,3>t={pc(v&layer[1]),pc(v&layer[2]),pc(v&layer[3])};ct.push_back(itp.count(t)?itp[t]:-1);}}
 {ifstream f(pre+"-processed.in");int g,n;while(f>>g>>n){for(int i=0;i<n;i++){int a;f>>a;if(ct[a]>=0)G[g].ids.push_back(a);}}}
 ifstream fch(av[3]);ofstream fo(av[4]),cutout(string(av[4])+".w");int gi,n0;long long tot=0,left=0;set<int>closed;
 if(ac>5){ifstream f(av[5]);string l;while(getline(f,l))if(l.find(" cert 1 ")!=string::npos)closed.insert(stoi(l));}
 while(fch>>gi>>n0){vector<int>v(n0);for(int&k:v)fch>>k;if(closed.count(gi))continue;
 auto&g=G[gi];auto&P=pfs[g.E];int N=g.ids.size(),nf=63+T;vector<HighsInt>st,idx;vector<double>val,lo(nf),up(nf,60),obj(nf),rlo(N,-1e30),rup(N,0);
 for(int i=0;i<63;i++){obj[i]=g.d[i];up[i]=g.d[i]>0;st.push_back(idx.size());if(!g.d[i])continue;for(int h=0;h<N;h++)if(ar[g.ids[h]]>>i&1){idx.push_back(h);val.push_back(1);}}
 for(int t=0;t<T;t++){st.push_back(idx.size());for(int h=0;h<N;h++)if(ct[g.ids[h]]==t){idx.push_back(h);val.push_back(-1);}}
 void*lp=Highs_create();Highs_setBoolOptionValue(lp,"output_flag",0);Highs_setStringOptionValue(lp,"presolve","off");Highs_setIntOptionValue(lp,"threads",1);Highs_setStringOptionValue(lp,"solver","simplex");
 auto r=Highs_passLp(lp,nf,N,idx.size(),kHighsMatrixFormatColwise,kHighsObjSenseMaximize,0,obj.data(),lo.data(),up.data(),rlo.data(),rup.data(),st.data(),idx.data(),val.data());assert(!r);
 vector<int>pos;int call=0,wrote=0;map<int,long long>hits;
 while(call<cap&&!v.empty()){
  int at=(call%4==0?v.size()/2:call%4==1?v.size()-1:call%4==2?0:v.size()/4);int o=v[at];for(int i=0;i<T;i++)obj[63+i]=0;for(auto[t,c]:P[o].c)obj[63+t]=-c;
  Highs_changeColsCostByRange(lp,63,nf-1,obj.data()+63);Highs_run(lp);vector<double>x(nf);Highs_getSolution(lp,x.data(),nullptr,nullptr,nullptr);
  vector<int>y(63),mx(T);I target=0;bool ok=true;for(int i=0;i<63;i++){if(!isfinite(x[i])||abs(x[i])>2){ok=false;break;}y[i]=max(0,(int)llround(100000*x[i]));target+=(I)y[i]*g.d[i];}
  if(ok){for(int h:g.ids){int w=0;for(U u=ar[h];u;u&=u-1)w+=y[__builtin_ctzll(u)];mx[ct[h]]=max(mx[ct[h]],w);}
   vector<int>nv;for(int k:v){I z=0;for(auto[t,c]:P[k].c)z+=(I)mx[t]*c;if(z>=target)nv.push_back(k);}
   if(nv.size()<v.size()){cutout<<gi;for(int a:y)cutout<<" "<<a;cutout<<endl;wrote++;}
   v.swap(nv);
  }
  auto it=find(v.begin(),v.end(),o);if(it!=v.end()){pos.push_back(o);v.erase(it);}
  call++;
 }
 v.insert(v.end(),pos.begin(),pos.end());sort(v.begin(),v.end());fo<<gi<<" "<<v.size();for(int o:v)fo<<" "<<o;fo<<endl;Highs_destroy(lp);
 cout<<gi<<" profiles "<<n0<<" left "<<v.size()<<" duals "<<wrote<<" runs "<<call<<endl;tot+=n0;left+=v.size();
 }
 cout<<"TOTAL input "<<tot<<" exact surviving "<<left<<endl;return 0;
}
