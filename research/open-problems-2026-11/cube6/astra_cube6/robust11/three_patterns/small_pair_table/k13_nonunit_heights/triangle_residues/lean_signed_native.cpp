// CORE uses only elementary graph margins, exact nonnegative integer enumeration, actual 128 native evaluations.
#include <unordered_map>
// Native graph inversion. Ordinary integer arithmetic, no LP, no Walsh basis, no frozen orientation files.
// argv input format file with lines: shape_name targetk holeh n5 n41 n32 n311 n221 n2111 ncuts.
// All seven singleton demands exactly k are assumed here, not inferred. The possible marked edge is arbitrary.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using I7=array<int,7>;using I21=array<int,21>;using I35=array<int,35>;using L=long long;
using B=I7;using U=uint32_t;
struct Row{B c{};I7 S{};I21 P{};I35 T{};int type;};vector<Row> rr;vector<int>fam[7];map<B,int> idx;int ep[7][7],tc[35][3],te[35][3],edgeP[21][2],sub[128];vector<vector<int>>perm;vector<array<unsigned short,462>>act;vector<int> rootG;I7 ones;I21 pairs;I35 tris;I7 hist,sig,d,lo,up,trone,odeg,y;I21 two,m0,X,cap,Ori;int k,h,T,P,b,z;I7 cnt{};string name;vector<int>ord,selected;bool got=false,control=false;int pin=-1;L seen=0,degree=0,modokay=0,ge=0,trues=0,orient=0,yes=0;
int pv(const B&c,int s){int t=0;for(int i=0;i<7;i++)if(s>>i&1)t+=c[i];return t==1;}
void init(){int E=0,F=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){ep[i][j]=ep[j][i]=E;edgeP[E][0]=i;edgeP[E++][1]=j;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int u=j+1;u<7;u++){tc[F][0]=i;tc[F][1]=j;tc[F][2]=u;te[F][0]=ep[i][j];te[F][1]=ep[i][u];te[F++][2]=ep[j][u];}B C;auto wr=[&](auto&&self,int i,int rem)->void{if(i<6){for(int v=0;v<=rem;v++){C[i]=1-v;self(self,i+1,rem-v);}return;}C[i]=1-rem;Row R;R.c=C;map<int,int>M;for(int v:C)M[1-v]++;R.type=M[5]?0:M[4]?1:M[3]&&M[2]?2:M[3]?3:M[2]>=2?4:M[2]?5:6;for(int i=0;i<7;i++)R.S[i]=C[i]==1;for(int e=0;e<21;e++)R.P[e]=C[edgeP[e][0]]+C[edgeP[e][1]]==1;for(int t=0;t<35;t++)R.T[t]=C[tc[t][0]]+C[tc[t][1]]+C[tc[t][2]]==1;int j=rr.size();idx[C]=j;fam[R.type].push_back(j);rr.push_back(R);};wr(wr,0,5);assert(rr.size()==462);assert(fam[0].size()==7&&fam[1].size()==42&&fam[6].size()==21);
for(int i=0;i<5040;i++)rootG.push_back(i);}
void add(int j,int f){for(int i=0;i<7;i++)ones[i]+=f*rr[j].S[i];for(int i=0;i<21;i++)pairs[i]+=f*rr[j].P[i];for(int i=0;i<35;i++)tris[i]+=f*rr[j].T[i];}
// Enumerate all loopless bounded integer multigraphs with the specified degrees. Temporary count vector initially all zero.
template<class F> bool graphs(I7 s,const I21&ub,I21&m,F&&finish){
 auto step=[&](auto&&self)->bool{int r=-1,mind=99;for(int i=0;i<7;i++)if(s[i]){int total=0,nc=0;for(int j=0;j<7;j++)if(j!=i&&s[j]){int a=min(s[j],ub[ep[i][j]]-m[ep[i][j]]);total+=a;nc+=a>0;}if(total<s[i])return false;if(nc<mind)r=i,mind=nc;}if(r<0)return finish();int orig=s[r];s[r]=0;auto assign=[&](auto&&a,int j,int left)->bool{if(!left)return self(self);if(j>=7)return false;if(j==r)return a(a,j+1,left);int capacity=0;for(int t=j;t<7;t++)if(t!=r)capacity+=min(s[t],ub[ep[r][t]]-m[ep[r][t]]);if(capacity<left)return false;int e=ep[r][j];for(int q=0;q<=min(left,min(s[j],ub[e]-m[e]));q++){s[j]-=q;m[e]+=q;bool v=a(a,j+1,left-q);s[j]+=q;m[e]-=q;if(v)return true;}return false;};bool ok=assign(assign,0,orig);s[r]=orig;return ok;};return step(step);}
bool materialize(int marked){vector<int>deck=selected;I7 ny=y;auto go=[&](auto&&self,int e)->bool{if(e==21){if(*max_element(ny.begin(),ny.end()))return false;vector<int>w(128);for(int j:deck)for(int v=1;v<128;v++)w[v]+=pv(rr[j].c,v);int mark=(1<<edgeP[marked][0])|(1<<edgeP[marked][1]);for(int v=1;v<127;v++){if(v==mark||v==(127^mark)){assert(w[v]==h);}else if(w[v]<k)abort();}for(int i=0;i<7;i++)assert(w[1<<i]==sig[i]);assert(deck.size()==accumulate(cnt.begin(),cnt.end(),0));cout<<"TRUE "<<name<<" marked "<<mark<<" original unit ids";for(int j:deck)cout<<' '<<j;cout<<endl;return true;}
 int a=edgeP[e][0],s=edgeP[e][1],old=deck.size();B cut{};cut[a]=cut[s]=1;for(int j=0;j<X[e];j++)deck.push_back(idx.at(cut));int p0=deck.size();
 for(int m=0;m<=Ori[e];m++){int n=Ori[e]-m;if(m>ny[a]||n>ny[s])continue;B R;R.fill(1);R[a]=0;R[s]=-3;for(int j=0;j<m;j++)deck.push_back(idx.at(R));R[a]=-3;R[s]=0;for(int j=0;j<n;j++)deck.push_back(idx.at(R));ny[a]-=m;ny[s]-=n;bool ok=self(self,e+1);ny[a]+=m;ny[s]+=n;deck.resize(p0);if(ok)return true;}deck.resize(old);return false;};return go(go,0);}
bool checkorientation(int q){for(int a=1;a<127;a++){int deg=0;for(int i=0;i<7;i++)if(a>>i&1)deg+=y[i];for(int e=0;e<21;e++)if((a>>edgeP[e][0]&1)&&(a>>edgeP[e][1]&1))deg-=Ori[e];if(deg<0)return false;}orient++;assert(materialize(q));got=true;yes++;return true;}
bool pairsfull(){int bad=-1,three=-1;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];cap[e]=pairs[e]+d[i]+d[j]-2*X[e]+y[i]+y[j]-k;if(cap[e]<0){if(bad>=0||cap[e]+k-h<0)return false;bad=e;}/* no graph multiplicity bound is imposed */}
 for(int q=0;q<21;q++){if((bad!=-1&&q!=bad)||(three!=-1&&q!=three))continue;cap[q]+=k-h;I7 marg;for(int i=0;i<7;i++){int v=-odeg[i];for(int j=0;j<7;j++)if(i!=j)v+=cap[ep[i][j]];marg[i]=v;}if(*min_element(marg.begin(),marg.end())>=0&&*max_element(marg.begin(),marg.end())<=P&&cap[q]<=min(odeg[edgeP[q][0]],odeg[edgeP[q][1]])){assert(accumulate(marg.begin(),marg.end(),0)==2*P);I21 ub=cap,pe{};ub[q]=0;if(graphs(marg,ub,pe,[&](){for(int e=0;e<21;e++)Ori[e]=cap[e]-pe[e];return checkorientation(q);}))return true;}cap[q]-=k-h;}return false;}
bool tryX(){for(int t=0;t<35;t++){int c=tris[t];for(int i:tc[t])c+=d[i];for(int e:te[t])c-=2*X[e];if(c<k)return false;}trues++;auto choose=[&](auto&&self,int i,int n)->bool{if(i==7)return n==0?pairsfull():false;int rem=0;for(int j=i+1;j<7;j++)rem+=odeg[j];for(y[i]=max(0,n-rem);y[i]<=min(odeg[i],n);y[i]++)if(self(self,i+1,n-y[i]))return true;return false;};return choose(choose,0,b);}
void setup(){b=cnt[1];z=cnt[6];sig.fill(k);got=false;seen=degree=modokay=ge=trues=orient=yes=0;P=T=0;int sc=0;for(int i=0;i<7;i++){auto &r=rr[fam[i].front()];sc+=accumulate(r.S.begin(),r.S.end(),0)*cnt[i];P+=accumulate(r.P.begin(),r.P.end(),0)*cnt[i];T+=accumulate(r.T.begin(),r.T.end(),0)*cnt[i];}P-=20*k+h;T-=35*k;assert(P>=0&&T>=0&&sc==7*k);ord.clear();for(int t:{2,4,3,5,0})for(int i=0;i<cnt[t];i++)ord.push_back(t);}
using U64=uint64_t;

int ff[35][4],TT[35],check[15][35];I7 dT{};I21 coT{};I35 W0{},Rem{};vector<int>zz;vector<pair<int,int>>atom;vector<int>arow[7][35];bool plantMode=false;L oriented=0,validX=0;
int code(I35 const&a){for(auto&w:check){int v=0;for(int t=0;t<35;t++)v+=w[t]*a[t];if(v%3)return 1;}return 0;}
namespace Joint{I7 Di[462];I21 F[462];}
namespace Quota{I7 U[462];}
void leanprep(){std::map<int,int> ix;int ny[35]{};for(int t=0;t<35;t++){int m=0;for(int i:tc[t])m|=1<<i;ix[m]=t;}
 for(int r=0;r<462;r++){int f=rr[r].type,v=0;for(int i=0;i<7;i++)if(f==5?rr[r].c[i]==0:rr[r].c[i]<=0)v|=1<<i;if(f==5){int t=ix.at(v);ff[t][ny[t]++]=r;}if(f==3||f==4)arow[f][ix.at(v)].push_back(r);for(int t=0;t<35;t++)if(rr[r].T[t]){for(int i:tc[t])Joint::Di[r][i]++;for(int e:te[t])Joint::F[r][e]++;}for(int i=0;i<7;i++)Quota::U[r][i]=2*rr[r].S[i]-Joint::Di[r][i];for(int e=0;e<21;e++)Joint::F[r][e]-=Joint::Di[r][edgeP[e][0]]+Joint::Di[r][edgeP[e][1]];}for(int n:ny)assert(n==4);}
bool recover(){if(plantMode){return false;}oriented++;trone={};two={};for(int t=0;t<35;t++){for(int i:tc[t])trone[i]+=tris[t];for(int e:te[t])two[e]+=tris[t];}
 for(int i=0;i<7;i++){int v=dT[i]+15*k-8*z-trone[i];if(v<0||v%2)return false;d[i]=v/2;odeg[i]=d[i]-k+ones[i]+b;if(odeg[i]<0||odeg[i]>b)return false;}
 if(accumulate(d.begin(),d.end(),0)!=2*z)return false;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];int v=2*(d[i]+d[j])+2*z+two[e]-5*k-coT[e];if(v<0||v%6)return false;X[e]=v/6;}
 for(int i=0;i<7;i++){int a=0;for(int j=0;j<7;j++)if(j!=i)a+=X[ep[i][j]];if(a!=d[i])return false;}
 for(int t=0;t<35;t++){int s=tris[t];for(int i:tc[t])s+=d[i];for(int e:te[t])s-=2*X[e];if(s!=k+TT[t])return false;}
 validX++;return tryX();}
void orientZ(int at,int prev){if(at==(int)zz.size()){recover();return;}int t=zz[at];for(int a=(at&&zz[at-1]==t?prev:0);a<4;a++){int j=ff[t][a];selected.push_back(j);add(j,1);orientZ(at+1,a);add(j,-1);selected.pop_back();if(got)return;}}
unsigned cycleSwap[35][4];long long semivalid=0,parpass=0;
void preSwap(){for(int t=0;t<35;t++){int u=-1;auto &c=rr[ff[t][0]].c;for(int k=0;k<7;k++)if(c[k]<0)u=k;assert(u>=0);for(int a=1;a<4;a++){int v=-1;for(int k=0;k<7;k++)if(rr[ff[t][a]].c[k]<0)v=k;assert(v>=0&&v!=u);for(int k=0;k<7;k++)if(c[k]!=0&&k!=u&&k!=v)cycleSwap[t][a]^=(1u<<ep[u][k])|(1u<<ep[v][k]);assert(__builtin_popcount(cycleSwap[t][a])==4);}}}
void parityOrient(){for(int t:zz)add(ff[t][0],1);I7 t1{},D;I21 t2{};for(int t=0;t<35;t++){for(int i:tc[t])t1[i]+=tris[t];for(int e:te[t])t2[e]+=tris[t];}bool ok=true;unsigned target=0;for(int i=0;i<7;i++){int v=dT[i]+15*k-8*z-t1[i];if(v%2){ok=false;break;}D[i]=v/2;int od=D[i]-k+ones[i]+b;if(od<0||od>b){ok=false;break;}}
 if(ok){for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1],v=2*(D[i]+D[j])+2*z+t2[e]-5*k-coT[e];if(v%3){ok=false;break;}if((v/3)%2)target|=1u<<e;}}
 for(int t:zz)add(ff[t][0],-1);if(!ok)return;semivalid++;int n=zz.size(),m=n/2;vector<pair<unsigned,int>>p0;p0.reserve(1u<<(2*m));auto emit=[&](auto&&rec,int i,int end,unsigned h,int cd,auto&&f)->void{if(i==end){f(h,cd);return;}for(int a=0;a<4;a++)rec(rec,i+1,end,h^cycleSwap[zz[i]][a],(cd<<2)+a,f);};
 emit(emit,0,m,0,0,[&](unsigned h,int cd){p0.push_back({h,cd});});sort(p0.begin(),p0.end());emit(emit,m,n,0,0,[&](unsigned h,int cd){unsigned z=target^h;auto it=lower_bound(p0.begin(),p0.end(),make_pair(z,0));for(;it!=p0.end()&&it->first==z;it++){parpass++;int ini=selected.size();unsigned long long joint=((unsigned long long)it->second<<(2*(n-m)))|cd;for(int i=0;i<n;i++){int row=ff[zz[i]][(joint>>(2*(n-1-i)))&3];add(row,1);selected.push_back(row);}recover();while(selected.size()>ini){add(selected.back(),-1);selected.pop_back();}if(got)return;}});}
// Only a=c=0. Enumerate the TRUE 311/221 endpoint-degree patterns separately; join them by singleton quotas.
namespace PortJoin{
using ull=unsigned long long;struct Assignment{unsigned phase=0;std::array<short,13>a{};};
struct Entry{std::vector<Assignment>x;I7 deg{};};struct Corpus{std::unordered_map<ull,int>lookup;std::vector<Entry>groups;I7 max{};};
static std::map<std::pair<int,std::vector<int>>,Corpus> cache;I7 val,qd;
inline ull code(I7 const&p){ull r=0;for(int i=0;i<7;i++){assert(p[i]>=0&&p[i]<16);r|=ull(p[i])<<(4*i);}return r;}
Corpus make(std::vector<int>const&L,int ty){Corpus v;I7 de{};Assignment a;for(int t:L)for(int i:tc[t])v.max[i]++;auto rec=[&](auto&&self,int j,int last,unsigned m)->void{if(j==L.size()){auto hash=code(de);auto u=v.lookup.find(hash);int n;if(u==v.lookup.end()){n=v.groups.size();v.lookup[hash]=n;v.groups.push_back({{},de});}else n=u->second;a.phase=m;v.groups[n].x.push_back(a);return;}auto const&A=arow[ty][L[j]];for(int i=j&&L[j]==L[j-1]?last:0;i<3;i++){int r=A[i],s=-1;for(int n:tc[L[j]])if(rr[r].c[n]==(ty==3?-2:0))s=n;assert(s>=0);a.a[j]=r;de[s]++;self(self,j+1,i,m);de[s]--;}};rec(rec,0,0,0);return v;}
Corpus& get(std::vector<int>const&L,int ty){auto k=std::make_pair(ty,L);auto it=cache.find(k);if(it==cache.end())it=cache.emplace(k,make(L,ty)).first;return it->second;}
}
namespace FastOwner{
namespace DI{
using Deck=std::array<signed char,12>;using ull=unsigned long long;
std::unordered_map<ull,vector<Deck>> dic;I35 old;int dt=-1;I7 di{},wi,ei,ni,oi{},ui{},base{};Deck ds{};vector<int> ee,rrD;I7 extraU{};vector<int>exrows;int r3[35][7];bool prepared=false;long long scans=0,hits=0,physical=0;
ull code(I7 const&m){ull v=0;for(int i=0;i<7;i++)v|=(ull)m[i]<<(4*i);return v;}
void tab(int q,int j){if(q==cnt[3]){dic[code(di)].push_back(ds);return;}for(int t=j;t<35;t++)if(Rem[t]){Rem[t]--;for(int i:tc[t])di[i]++;ds[q]=t;tab(q+1,t);for(int i:tc[t])di[i]--;Rem[t]++;}}
void dori(Deck const&xs,int at,int last,I7&left,vector<int>const&E){if(got)return;if(at==cnt[3]){scans++;physical++;I35 w=Rem;for(int j=0;j<cnt[3];j++)w[(int)xs[j]]--;dT={};coT={};for(int t=0;t<35;t++){TT[t]=w[t];for(int i:tc[t])dT[i]+=w[t];for(int e:te[t])coT[e]+=w[t];}assert(selected.empty());for(auto ls:{&E,(vector<int>const*)&rrD,(vector<int>const*)&exrows})for(int r:*ls){selected.push_back(r);add(r,1);}parityOrient();while(!selected.empty()){add(selected.back(),-1);selected.pop_back();}return;}int t=xs[at];for(int i:tc[t])if(i>=last&&left[i]){int r=r3[t][i];left[i]--;rrD.push_back(r);dori(xs,at+1,at+1<cnt[3]&&xs[at+1]==t?i:0,left,E);rrD.pop_back();left[i]++;if(got)return;}}
#include "binary_opposite_owner.hpp"
#include "degree_opposite_exact.hpp"
#include "all_opposite_graphs.hpp"
void ends(int i,int oo,int uu,PortJoin::Corpus&E,int C){if(got)return;if(i==7){if(oo||uu)return;for(auto const&g:E.groups){I7 m;bool ok=true;for(int q=0;q<7;q++){m[q]=base[q]+g.deg[q];if(m[q]<ui[q]||m[q]>cnt[3]){ok=false;break;}}if(!ok)continue;if(cnt[5]<=4){for(auto const&ed:g.x){std::vector<int> EV;for(int k=0;k<cnt[4];k++)EV.push_back(ed.a[k]);if(cnt[3]<=7)BXTab::run(m,EV);else XG::run(m,EV);if(got)return;}}else{auto p=dic.find(code(m));if(p==dic.end())continue;hits++;for(auto const&ed:g.x){std::vector<int> EV;for(int k=0;k<cnt[4];k++)EV.push_back(ed.a[k]);for(auto const&xs:p->second){I7 left=ui;BX::start(xs,left,EV);if(got)return;}}}}return;}
 for(int u=0;u<=min(uu,wi[i]-ei[i]);u++){int zz=C+wi[i]+extraU[i]-3*ei[i]-3*ni[i]+4*u;int o=(2*((zz%3+3)%3))%3;for(;o<=min(b,oo);o+=3){if((zz-2*o)%6)continue;int v=(zz-2*o)/6;if(v>cnt[3]||v+E.max[i]<u)continue;ui[i]=u;oi[i]=o;base[i]=v;ends(i+1,oo-o,uu-u,E,C);}}}
void rare(int ty,int n,int lo,PortJoin::Corpus&E,int C){if(got)return;if(!n){if(ty==0)rare(2,cnt[2],0,E,C);else ends(0,2*b,cnt[3],E,C);return;}for(int v=lo;v<(int)fam[ty].size()&&!got;v++){int r=fam[ty][v];for(int i=0;i<7;i++)extraU[i]+=Quota::U[r][i];exrows.push_back(r);rare(ty,n-1,v,E,C);exrows.pop_back();for(int i=0;i<7;i++)extraU[i]-=Quota::U[r][i];}}
void run(){if(PortJoin::cache.size()>240)PortJoin::cache.clear();if(!prepared){prepared=true;for(int t=0;t<35;t++)for(int r:arow[3][t])for(int i:tc[t])if(rr[r].c[i]==-2)r3[t][i]=r;}assert(cnt[3]<12&&cnt[4]<=8);if(cnt[5]>4&&(Rem!=old||dt!=cnt[3])){dic.clear();dt=cnt[3];old=Rem;di={};tab(0,0);}
 wi=ei=ni={};ee.clear();for(auto [ty,t]:atom){assert(ty==4);ee.push_back(t);for(int i:tc[t])ei[i]++;}for(int t=0;t<35;t++)for(int i:tc[t])wi[i]+=W0[t];for(int t:zz)for(int i:tc[t])ni[i]++;auto&E=PortJoin::get(ee,4);extraU={};exrows.clear();rare(0,cnt[0],0,E,13*k-8*z-3*cnt[5]+2*b+cnt[3]-4*cnt[4]);}
}
}
// Classify B first. Recover ALL unmarked E and Y with real residual t+D=B+2E-3Y>=0.
// Presently relies on a full signed-image catalogue (or explicit prefix CONTROL, never an absence proof).
namespace SFront{
using ZZ=I35;ZZ B{},ET{},YT{},avail{};vector<array<unsigned char,35>> G;vector<int>gi;int extra,match,process,mode,required;long long allB=0,tierB=0,validB=0,Es=0,Ys=0,physicalB=0,eu=0;
void preG(){map<int,int>ix;for(int t=0;t<35;t++)ix[(1<<tc[t][0])|(1<<tc[t][1])|(1<<tc[t][2])]=t;I7 a{0,1,2,3,4,5,6};do{array<unsigned char,35>r{};for(int t=0;t<35;t++){int m=0;for(int i:tc[t])m|=1<<a[i];r[t]=ix.at(m);}G.push_back(r);}while(next_permutation(a.begin(),a.end()));assert(G.size()==5040);}
void last(){Ys++;if(!mode)return;for(int t=0;t<35;t++){W0[t]=B[t]+3*ET[t]-3*YT[t];Rem[t]=W0[t]-ET[t];assert(Rem[t]>=0);}atom.clear();zz.clear();for(int t=0;t<35;t++){for(int j=0;j<ET[t];j++)atom.push_back({4,t});for(int j=0;j<YT[t];j++)zz.push_back(t);}FastOwner::DI::run();}
void chooseY(int lo,int n,vector<int>const&g){if(got)return;if(!n){last();return;}int mx=0;for(int t=lo;t<35;t++)mx+=avail[t];if(mx<n)return;for(int t=lo;t<35&&!got;t++)if(avail[t]){bool ok=true;for(int a:g)if(G[a][t]<t){ok=false;break;}if(!ok)continue;vector<int>h;for(int a:g)if(G[a][t]==t)h.push_back(a);avail[t]--;YT[t]++;chooseY(t,n-1,h);YT[t]--;avail[t]++;}}
void es(int lo,int n,vector<int>const&g){if(got)return;if(!n){Es++;int ub=0;for(int t=0;t<35;t++){int v=B[t]+2*ET[t];assert(v>=0);avail[t]=v/3;ub+=avail[t];}if(ub<cnt[5])return;eu++;YT={};chooseY(0,cnt[5],g);return;}for(int t=lo;t<35&&!got;t++){bool ok=true;for(int a:g)if(G[a][t]<t){ok=false;break;}if(!ok)continue;vector<int>h;for(int a:g)if(G[a][t]==t)h.push_back(a);ET[t]++;es(t,n-1,h);ET[t]--;}}
void frame(){allB++;I35 raw{};int q=cnt[4],su=0;for(int t=0;t<35;t++){raw[t]=((B[t]+k)%3+3)%3;su+=B[t];ET[t]=(max(0,-B[t])+1)/2;q-=ET[t];}assert(su==T+cnt[3]-2*cnt[4]+3*cnt[5]&&q>=0);if(q!=extra&&extra>=0)return;tierB++;if(code(raw))return;validB++;
 vector<int>g;for(int a=0;a<5040;a++){bool ok=true;for(int t=0;t<35;t++)if(B[t]!=B[G[a][t]]){ok=false;break;}if(ok)g.push_back(a);}assert(!g.empty());auto b0=Ys;es(0,q,g);physicalB+=(Ys>b0);if(tierB%500==0)cerr<<"signedB checkpoint "<<tierB<<" Eorbits "<<Es<<" truefibre-reps "<<Ys<<endl;}
}
#include "derive_native_check.hpp"
int main(int ac,char**av){assert(ac==5);init();leanprep();preSwap();deriveTernary();SFront::preG();ifstream f(av[1]);assert(f>>name>>k>>h);for(int&i:cnt)f>>i;assert(f);string w;assert(!(f>>w));setup();SFront::extra=stoi(av[3]);SFront::mode=stoi(av[4]);ifstream p(av[2]);bool whole=false;while(p>>w){if(w=="potential"){for(int&i:SFront::B)p>>i;assert(p);SFront::frame();if(got)break;}else if(w=="SUMMARY"){string line;getline(p,line);istringstream z(line);int k0,L,e;z>>k0>>L>>e;assert(k0==k&&L==T+cnt[3]-2*cnt[4]+3*cnt[5]&&e==cnt[4]);string u;while(z>>u)if(u=="integralB"){long long N;z>>N;assert(N==SFront::allB);whole=true;}break;}else assert(false);}assert(got||whole);cout<<"SIGNED_POTENTIAL "<<name<<" tier "<<SFront::extra<<" mode "<<SFront::mode<<" verdict "<<(got?"YES":SFront::mode?"NO":"COUNT")<<" allB "<<SFront::allB<<" tierB "<<SFront::tierB<<" ternary "<<SFront::validB<<" E-lists "<<SFront::Es<<" E-eligible "<<SFront::eu<<" B-with-EY "<<SFront::physicalB<<" EY-lists "<<SFront::Ys<<" degree-meets "<<FastOwner::DI::hits<<" high-cells "<<FastOwner::DI::physical<<" graph-table-requests "<<FastOwner::DI::BXTab::asks<<" graph-table-exact "<<FastOwner::DI::BXTab::matches<<" XG-tries "<<FastOwner::DI::XG::trials<<" XG-degree-shadows "<<FastOwner::DI::XG::shadows<<" XG-graphs "<<FastOwner::DI::XG::graphsDone<<" XG-partitions "<<FastOwner::DI::XG::ownersDone<<" actual-oriented "<<orient<<endl;return 0;}