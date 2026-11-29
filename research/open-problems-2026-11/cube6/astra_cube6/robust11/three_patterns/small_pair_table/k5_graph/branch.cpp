// Given fixed cut graph and exact plane-type census, exhaust by integer
// branch-and-bound. The dynamic LP supplies integer dual row weights. Integer
// dual verification, interval narrowing, Gauss consistency and case splits
// are the only rejection mechanisms. Artificial LP columns cannot certify anything.
#include <bits/stdc++.h>
#include "interfaces/highs_c_api.h"
using namespace std;using U=uint64_t;using I=long long;using J=__int128_t;const I Q=1000000;
int K,M;vector<U> AS;int sz(U x){return __builtin_popcountll(x);}vector<int>rankV,pat;U layer[64]={};int nl=0;
struct Case{
 int n,R,S,T,h;vector<int>ids,grp,marked;vector<vector<int>>idx,rows;vector<int>LL,UU,initialL,initialU,cl,cu,rl,ru;void* lp;I nodes=0,limit,gf=0,duals=0,integ=0;bool positive=false,incomplete=false;vector<int>wit;
 void add(vector<int> a,int lo,int hi){rows.push_back(move(a));LL.push_back(lo);UU.push_back(hi);}
 Case(istream&f, long long lim){
  limit=lim;int rr;f>>n>>h>>rr;assert(n>0 && h>0);for(int i=0;i<n;i++)ids.push_back(i);S=1;grp.assign(n,0);std::vector<int>need{h};T=64;
  for(int t=0;t<rr;t++){int a,b,k;f>>a>>b>>k;vector<int>v(k);for(int&j:v){f>>j;assert(0<=j&&j<n);}add(v,a,b);}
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
  int t=0;for(int i=0;i<R;i++)t+=rl[i]==ru[i];if(t<3)return true;
  vector<int>v;for(int i=0;i<n;i++)if(l[i]!=u[i])v.push_back(i);int nn=v.size(),w=(nn+1+63)/64;
  vector<int>loc(n,-1);for(int j=0;j<nn;j++)loc[v[j]]=j;
  vector<vector<U>> bas(nn);for(int i=0;i<R;i++)if(rl[i]==ru[i]){
   vector<U> b(w);int r=rl[i];for(int j:rows[i]){if(loc[j]==-1)r-=l[j];else b[loc[j]/64]|=1ull<<(loc[j]%64);}if(r&1)b[nn/64]|=1ull<<(nn%64);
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
    int dl=max(l[i],mi),du=min(u[i],ma);if(dl>du)return;ch|=(l[i]!=dl||u[i]!=du);l[i]=dl;u[i]=du;
    for(int j:rows[i]){int a=max(L[j],Uu[j]-(ma-dl)),b=min(Uu[j],L[j]+(du-mi));if(a>b)return;ch|=(L[j]!=a||Uu[j]!=b);L[j]=a;Uu[j]=b;}
   }if(!ch)break;}
  if(!gauss(L,Uu,l,u))return;
  // A fully fixed box never depends on what a floating LP happens to return.
  // Finite integral evaluation also allows LP proposal corruption to safely fail.
  if(L==Uu){
   if(accumulate(L.begin(),L.end(),0)!=h)return;
   for(int i=0;i<R;i++){int val=0;for(int j:rows[i])val+=L[j];if(val<l[i]||val>u[i])return;}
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
  if(integral)for(int i=0;i<R;i++){int v=0;for(int j:rows[i])v+=xx[j];if(v<l[i]||v>u[i]){integral=false;break;}}
  if(integral&&accumulate(xx.begin(),xx.end(),0)==h){positive=true;for(int j=0;j<n;j++)for(int a=0;a<xx[j];a++)wit.push_back(ids[j]);return;}
  // Prefer a tight, geometrically identified placement count, but only for a
  // bounded number of levels. All subsequent variable splits remain exhaustive.
  int ir=-1,split=0;double br=0;for(int i=0;i<R;i++){if(l[i]==u[i])continue;double v=0;for(int j:rows[i])v+=x[j];double f=abs(v-round(v));
   if(!isfinite(v)||v<=l[i]+1e-6||v>=u[i]-1e-6||f<.15)continue;double sc=f*(i>=T?1.3:.85)/(1.+.25*(u[i]-l[i]));
   if(sc>br)ir=i,split=floor(v),br=sc;}
  if(ir>=0&&(depth<3||br>.42)){auto cap=u;cap[ir]=split;dfs(L,Uu,l,cap,depth+1);l[ir]=split+1;dfs(move(L),move(Uu),move(l),move(u),depth+1);return;}
  if(iv<0||best<=1e-7){for(int j=0;j<n;j++)if(L[j]<Uu[j]&&(iv<0||Uu[j]-L[j]<Uu[iv]-L[iv]))iv=j;if(iv<0)return;}
  int a=max(L[iv],min(Uu[iv]-1,(int)floor(x[iv])));auto cap=Uu;cap[iv]=a;dfs(L,cap,l,u,depth+1);L[iv]=a+1;dfs(move(L),move(Uu),move(l),move(u),depth+1);
 }
};
int main(int ac,char**av){
 ifstream f(av[1]);Case c(f,atoll(av[2]));assert(f);c.dfs(c.initialL,c.initialU,c.LL,c.UU,0);cout<<"SOURCE DFS exact nodes "<<c.nodes<<" duals "<<c.duals<<" gf "<<c.gf<<" complete "<<(!c.incomplete)<<" YES "<<c.positive<<endl;if(c.positive){cout<<"WITNESS";for(int x:c.wit)cout<<" "<<x;cout<<endl;}
}