// Given fixed cut graph and exact plane-type census, exhaust by integer
// branch-and-bound. The dynamic LP supplies integer dual row weights. Integer
// dual verification, interval narrowing, Gauss consistency and case splits
// are the only rejection mechanisms. Artificial LP columns cannot certify anything.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using U=uint64_t;using I=long long;using J=__int128_t;const I Q=1000000;
int K,M,curGraph;vector<unsigned> forced;vector<U> AS;int sz(U x){return __builtin_popcountll(x);}vector<int>rankV,pat;U layer[4]={};
struct ExtraRow{vector<int>x;unsigned allowed;};
struct Case{vector<unsigned>allowed;
 int n,R,S,T,h;vector<int>ids,grp,marked;vector<vector<int>>idx,rows;vector<int>LL,UU,initialL,initialU,cl,cu,rl,ru;void* lp;I nodes=0,limit,gf=0,duals=0,integ=0;bool positive=false,incomplete=false;vector<int>wit;
 void add(vector<int> a,int lo,int hi){rows.push_back(move(a));LL.push_back(lo);UU.push_back(hi);}
 Case(const vector<vector<int>>&groups,const vector<int>&need,const vector<int>&d,I lmt,const vector<ExtraRow>&ex){limit=lmt;h=accumulate(need.begin(),need.end(),0);S=groups.size();int layerSum[4]={};
  for(int t=0;t<S;t++){for(int j:groups[t]){ids.push_back(j);grp.push_back(t);}for(int a=1;a<=3;a++)layerSum[a]+=need[t]*sz(AS[groups[t][0]]&layer[a]);}
  for(int i=0;i<63;i++)layerSum[rankV[i]]-=d[i];n=ids.size();
  for(int i=0;i<63;i++){vector<int> s;for(int j=0;j<n;j++)if(AS[ids[j]]>>i&1)s.push_back(j);add(move(s),d[i],min(h,d[i]+layerSum[rankV[i]]));}
  for(int k=0;k<S;k++){vector<int>s;for(int j=0;j<n;j++)if(grp[j]==k)s.push_back(j);add(move(s),need[k],need[k]);}
  // Type-conditional Fourier bins: all candidates sharing a Walsh-six
  // coefficient or a Walsh-four (degree-two fallback) distinguished support.
  // Bin counts are nonnegative integers, even though LP solutions need not be.
  if(K==8){int E=__builtin_popcount(curGraph);for(int q=curGraph;q;q&=q-1){int at=__builtin_ctz(q);vector<int>s;for(int j=0;j<n;j++)if(forced[ids[j]]>>at&1)s.push_back(j);add(move(s),max(0,10-E),h);}}
  T=rows.size();for(int g=0;g<S;g++){
   int base=groups[g][0];vector<pair<int,int>>dsc;int layer=0;
   for(int z:{6,4,2}){map<int,int>fr;for(int v=1;v<128;v++)if(sz(v)==z){int wt=0;for(U y=AS[base];y;y&=y-1)wt+=(sz(pat[__builtin_ctzll(y)]&v)&1)?-1:1;fr[wt]++;}bool yes=false;for(auto [w,f]:fr)if(w&&f==1)yes=true;if(yes){layer=z;for(auto [w,f]:fr)if(w&&f==1)dsc.push_back({w,z});break;}}
   if(!layer)continue;
   // Up to one canonical placement per type, chosen by largest |coefficient|.
   sort(dsc.begin(),dsc.end(),[](auto a,auto b){return abs(a.first)>abs(b.first);});int wc=dsc.front().first;
   map<int,vector<int>>bin;for(int j=0;j<n;j++)if(grp[j]==g){int at=-1;
    for(int v=1;v<128;v++)if(sz(v)==layer){int s=0;for(U y=AS[ids[j]];y;y&=y-1)s+=(sz(pat[__builtin_ctzll(y)]&v)&1)?-1:1;
     if(s==wc){if(at!=-1){at=-2;break;}at=v;}}if(at>=0)bin[at].push_back(j);}
   bool complete=true;int nn=0;for(auto &[_,v]:bin)nn+=v.size();if(nn!=(int)groups[g].size())continue;
   if(bin.size()>1)for(auto &[key,s]:bin)if(s.size()>1)add(s,0,need[g]);
  }
  allowed.assign(rows.size(),~0u);unordered_map<int,int>idx0;for(int j=0;j<n;j++)idx0[ids[j]]=j;
  for(auto &z:ex){vector<int>vs;for(int os:z.x)if(idx0.count(os))vs.push_back(idx0[os]);unsigned a=z.allowed;
    if(!a)abort();int lo=__builtin_ctz(a),hi=31-__builtin_clz(a);add(move(vs),lo,hi);allowed.push_back(a);}
  R=rows.size();idx.resize(n);for(int i=0;i<R;i++)for(int j:rows[i])idx[j].push_back(i);
  cl.assign(n,0);cu.resize(n);for(int j=0;j<n;j++)cu[j]=need[grp[j]];rl=LL;ru=UU;initialL=cl;initialU=cu;
  vector<HighsInt>st,ix;vector<double>a,co(n+1,1),lb(n+1),ub(n+1),lo(2*R),up(2*R);
  for(int j=0;j<n;j++){st.push_back(ix.size());for(int i:idx[j]){ix.push_back(2*i);a.push_back(1);ix.push_back(2*i+1);a.push_back(1);}ub[j]=cu[j];}
  st.push_back(ix.size());for(int i=0;i<R;i++){ix.push_back(2*i);a.push_back(1);ix.push_back(2*i+1);a.push_back(-1);lo[2*i]=LL[i];up[2*i]=1e30;lo[2*i+1]=-1e30;up[2*i+1]=UU[i];}
  co[n]=1000;ub[n]=1000;
  lp=Highs_create();Highs_setBoolOptionValue(lp,"output_flag",0);Highs_setStringOptionValue(lp,"presolve","off");Highs_setStringOptionValue(lp,"solver","simplex");Highs_setIntOptionValue(lp,"threads",1);
  auto st0=Highs_passLp(lp,n+1,2*R,a.size(),kHighsMatrixFormatColwise,kHighsObjSenseMinimize,0,co.data(),lb.data(),ub.data(),lo.data(),up.data(),st.data(),ix.data(),a.data());assert(st0==0);
 }
 ~Case(){Highs_destroy(lp);}
 bool gauss(vector<int>&l,vector<int>&u,const vector<int>&rl,const vector<int>&ru){ // GF(2), with singleton residue tightening
  int t=0;for(int i=0;i<R;i++)t+=((rl[i]==ru[i])||(!(allowed[i]&0x55555555))||(!(allowed[i]&0xaaaaaaaa)));if(t<3)return true;
  vector<int>v;for(int i=0;i<n;i++)if(l[i]!=u[i])v.push_back(i);int nn=v.size(),w=(nn+1+63)/64;
  vector<int>loc(n,-1);for(int j=0;j<nn;j++)loc[v[j]]=j;
  vector<vector<U>> bas(nn);for(int i=0;i<R;i++)if(rl[i]==ru[i]||(!(allowed[i]&0x55555555))||(!(allowed[i]&0xaaaaaaaa))){
   vector<U> b(w);int r=(rl[i]==ru[i]?rl[i]:(!(allowed[i]&0x55555555)));for(int j:rows[i]){if(loc[j]==-1)r-=l[j];else b[loc[j]/64]|=1ull<<(loc[j]%64);}if(r&1)b[nn/64]|=1ull<<(nn%64);
   for(;;){int k=0;while(k<w&&!b[k])k++;if(k==w)break;int at=64*k+__builtin_ctzll(b[k]);if(at==nn){gf++;return false;}
    if(bas[at].empty()){bas[at]=move(b);break;}for(int h=k;h<w;h++)b[h]^=bas[at][h];}
  }
  for(int a=nn-1;a>=0;a--)if(!bas[a].empty()){
   int rhs=bool(bas[a][nn/64]&(1ull<<(nn%64)));bas[a][nn/64]&=~(1ull<<(nn%64));int nx=0;for(U v:bas[a])nx+=sz(v);
   if(nx==1){int p=v[a];if((l[p]&1)!=rhs)l[p]++;if((u[p]&1)!=rhs)u[p]--;if(l[p]>u[p])return false;}
  }return true;
 }
 void dfs(vector<int>L,vector<int>Uu,vector<int>l,vector<int>u,int depth){
  if(positive)return;if(nodes>=limit){incomplete=true;return;}nodes++;
  // Intersect binary row potentials with min/max over their variables, iterate to arc consistency.
  for(int rep=0;rep<4;rep++){bool ch=0;for(int i=0;i<R;i++){
    int mi=0,ma=0;for(int j:rows[i])mi+=L[j],ma+=Uu[j];
    int dl=max(l[i],mi),du=min(u[i],ma);while(dl<=du&&!(allowed[i]>>dl&1u))dl++;while(du>=dl&&!(allowed[i]>>du&1u))du--;if(dl>du)return;ch|=(l[i]!=dl||u[i]!=du);l[i]=dl;u[i]=du;
    for(int j:rows[i]){int a=max(L[j],Uu[j]-(ma-dl)),b=min(Uu[j],L[j]+(du-mi));if(a>b)return;ch|=(L[j]!=a||Uu[j]!=b);L[j]=a;Uu[j]=b;}
   }if(!ch)break;}
  if(!gauss(L,Uu,l,u))return;
  // A fully fixed box never depends on what a floating LP happens to return.
  // Finite integral evaluation also allows LP proposal corruption to safely fail.
  if(L==Uu){
   if(accumulate(L.begin(),L.end(),0)!=h)return;
   for(int i=0;i<R;i++){int val=0;for(int j:rows[i])val+=L[j];if(val<l[i]||val>u[i]||val<0||val>31||!(allowed[i]>>val&1u))return;}
   positive=true;for(int j=0;j<n;j++)for(int z=0;z<L[j];z++)wit.push_back(ids[j]);return;
  }

  if(accumulate(L.begin(),L.end(),0)>h||accumulate(Uu.begin(),Uu.end(),0)<h)return;
  for(int j=0;j<n;j++)if(cl[j]!=L[j]||cu[j]!=Uu[j]){cl[j]=L[j];cu[j]=Uu[j];Highs_changeColBounds(lp,j,L[j],Uu[j]);}
  for(int i=0;i<R;i++){if(rl[i]!=l[i]){rl[i]=l[i];Highs_changeRowBounds(lp,2*i,l[i],1e30);}if(ru[i]!=u[i]){ru[i]=u[i];Highs_changeRowBounds(lp,2*i+1,-1e30,u[i]);}}
  Highs_run(lp);auto ms=Highs_getModelStatus(lp);vector<double>x(n+1),y(2*R);Highs_getSolution(lp,x.data(),nullptr,nullptr,y.data());
  vector<I>yp(R),yn(R),rc(n,Q);J b=0;
  for(int i=0;i<R;i++){for(int j=0;j<2;j++)if(!isfinite(y[2*i+j])||abs(y[2*i+j])>10000||ms!=kHighsModelStatusOptimal)y[2*i+j]=0;
   yp[i]=max<I>(0,llround(y[2*i]*Q));yn[i]=max<I>(0,llround(-y[2*i+1]*Q));b+=(J)yp[i]*l[i]-(J)yn[i]*u[i];
   for(int j:rows[i])rc[j]+=yn[i]-yp[i];}
  for(int j=0;j<n;j++)b+=(J)rc[j]*(rc[j]>=0?L[j]:Uu[j]);J m=(J)h*Q-b;if(m<0){duals++;return;}
  bool changed=false;
  for(int j=0;j<n;j++)if(rc[j]){J a=m/abs(rc[j]);if(a<Uu[j]-L[j]){if(rc[j]>0)Uu[j]=L[j]+(int)a;else L[j]=Uu[j]-(int)a;changed=true;}}
  for(int i=0;i<R;i++){if(yp[i]){J a=m/yp[i];if(a<u[i]-l[i]){u[i]=l[i]+(int)a;changed=true;}}
    if(yn[i]){J a=m/yn[i];if(a<u[i]-l[i]){l[i]=u[i]-(int)a;changed=true;}}}
  if(changed){dfs(move(L),move(Uu),move(l),move(u),depth);return;}
  vector<int>xx(n);bool integral=true;int iv=-1;double best=-1;for(int j=0;j<n;j++){
   if(!isfinite(x[j])||abs(x[j])>100000)x[j]=0;xx[j]=lround(x[j]);if(abs(x[j]-xx[j])>1e-6||xx[j]<L[j]||xx[j]>Uu[j])integral=false;
   double vv=abs(x[j]-xx[j]);if(L[j]<Uu[j]&&x[j]>L[j]+1e-6&&x[j]<Uu[j]-1e-6&&vv>best){iv=j;best=vv;}
  }
  if(integral)for(int i=0;i<R;i++){int v=0;for(int j:rows[i])v+=xx[j];if(v<l[i]||v>u[i]||!(allowed[i]>>v&1u)){integral=false;break;}}
  if(integral&&accumulate(xx.begin(),xx.end(),0)==h){positive=true;for(int j=0;j<n;j++)for(int a=0;a<xx[j];a++)wit.push_back(ids[j]);return;}
  // Prefer a tight, geometrically identified placement count, but only for a
  // bounded number of levels. All subsequent variable splits remain exhaustive.
  int ir=-1,split=0;double br=0;for(int i=0;i<R;i++){if(l[i]==u[i])continue;double v=0;for(int j:rows[i])v+=x[j];double f=abs(v-round(v));
   if(!isfinite(v)||v<=l[i]+1e-6||v>=u[i]-1e-6||f<.15)continue;double sc=f*(i>=T?1.3:.85)/(1.+.25*(u[i]-l[i]));
   if(sc>br)ir=i,split=floor(v),br=sc;}
  for(int i=T;i<R;i++)if(allowed[i]!=~0u&&l[i]<u[i]){
   double v=0;for(int j:rows[i])v+=x[j];int t=(int)round(v);if(t<l[i]||t>u[i]||(allowed[i]>>t&1)||abs(v-t)>.2)continue;
   ir=i;split=t;br=10;break;
  }
  if(ir>=0&&(depth<3||br>.42)){auto cap=u;cap[ir]=split;dfs(L,Uu,l,cap,depth+1);l[ir]=split+1;dfs(move(L),move(Uu),move(l),move(u),depth+1);return;}
  if(iv<0||best<=1e-7){for(int j=0;j<n;j++)if(L[j]<Uu[j]&&(iv<0||Uu[j]-L[j]<Uu[iv]-L[iv]))iv=j;if(iv<0)return;}
  int a=max(L[iv],min(Uu[iv]-1,(int)floor(x[iv])));auto cap=Uu;cap[iv]=a;dfs(L,cap,l,u,depth+1);L[iv]=a+1;dfs(move(L),move(Uu),move(l),move(u),depth+1);
 }
};
int main(int ac,char**av){K=atoi(av[1]);M=atoi(av[2]);string pre=av[3],input=av[4];I cap=atoll(av[5]);vector<vector<int>>d;vector<int>graph;{ifstream f(pre+".graphs");int i,g,E,o,n;while(f>>i>>g>>E>>o>>n){graph.push_back(g);d.emplace_back(63);for(int&z:d.back())f>>z;}}
 {ifstream f("nonedge.bin",ios::binary);U z;while(f.read((char*)&z,8))AS.push_back(z);}int r=0;for(int i=1;i<128;i++)if(sz(i)<=3){pat.push_back(i);rankV.push_back(sz(i));layer[sz(i)]|=1ull<<r++;}
 {ifstream f("forced5.bits",ios::binary);unsigned z;while(f.read((char*)&z,4))forced.push_back(z);}assert(forced.size()==AS.size());
 ifstream ext(av[6]);ifstream f(input);int g,o,ng,tot=0,open=0;long long nodes=0;while(f>>g>>o>>ng){vector<int>size(ng),want(ng);for(int t=0;t<ng;t++){int typ;f>>typ>>want[t]>>size[t];}
 vector<vector<int>>group(ng);for(int t=0;t<ng;t++){group[t].resize(size[t]);for(int&x:group[t])f>>x;}
 int eg,eo,nr;assert(ext>>eg>>eo>>nr);assert(eg==g&&eo==o);if(nr<0){cout<<g<<" opt "<<o<<" nodes 0 gf 0 closed 1 yes 0"<<endl;tot++;continue;}vector<ExtraRow>ex;
 for(int j=0;j<nr;j++){int n;unsigned w;ext>>w>>n;ExtraRow r;r.allowed=w;r.x.resize(n);for(int&v:r.x)ext>>v;ex.push_back(move(r));}
 curGraph=graph[g];Case c(group,want,d[g],cap,ex);c.dfs(c.initialL,c.initialU,c.LL,c.UU,0);cout<<g<<" opt "<<o<<" nodes "<<c.nodes<<" gf "<<c.gf<<" closed "<<(!c.incomplete)<<" yes "<<c.positive<<endl;
 if(c.positive){cout<<"WITNESS ";for(int x:c.wit)cout<<x<<' ';cout<<endl;return 0;}tot++;open+=c.incomplete;nodes+=c.nodes;}
 cout<<"TOTAL "<<tot<<" closed "<<tot-open<<" nodes "<<nodes<<endl;
}
