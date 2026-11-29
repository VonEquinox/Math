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
I7 G{0,1,2,3,4,5,6};do{array<unsigned short,462>x;for(int i=0;i<462;i++){B B1;for(int j=0;j<7;j++)B1[j]=rr[i].c[G[j]];x[i]=idx.at(B1);}act.push_back(x);rootG.push_back(rootG.size());}while(next_permutation(G.begin(),G.end()));}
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
const int M=14348907;int check[15][35],minusstep[35][3][243],ff[35][4];U64 g[35],gg[462];vector<unsigned char>dst;int TT[35];vector<pair<U64,U64>>tab;int tabY=-1, extra5=0;L leaf=0,matched=0,oriented=0,validX=0;I7 dT{};I21 coT{};I35 Target{};vector<int>zz;bool plantMode=false;vector<int>plantedZ,plantedOther;I35 plantT;bool plantedMatched=false;
int code(I35 const&a){int z=0,p=1;for(int i=0;i<15;i++){int v=0;for(int t=0;t<35;t++)v+=check[i][t]*a[t];int r=(v%3+3)%3;z+=p*r;p*=3;}return z;}
int subcode(int x,int t){return minusstep[t][0][x%243]+minusstep[t][1][x/243%243]+minusstep[t][2][x/(243*243)];}
void pre(const char* basis,const char*file){ifstream in(basis);for(auto&v:check)for(int&x:v){in>>x;assert(in&&0<=x&&x<3);}for(int j=0;j<35;j++)for(int q=0;q<3;q++)for(int x=0;x<243;x++){int out=0,z=x,m=1;for(int i=0;i<5;i++){out+=m*((z%3+3-check[5*q+i][j])%3);m*=3;z/=3;}minusstep[j][q][x]=out*(q==0?1:q==1?243:243*243);}
ifstream fin(file,ios::binary);dst.assign(istreambuf_iterator<char>(fin),{});assert(dst.size()==M||dst.size()==3*M);mt19937_64 rng(012345671);map<int,int>tidx;for(int t=0;t<35;t++)tidx[(1<<tc[t][0])|(1<<tc[t][1])|(1<<tc[t][2])]=t;
for(int om=0;om<7;om++){I7 L{};int a=0;for(int i=0;i<7;i++)if(i!=om)L[a++]=i;do{U64 w=rng();for(int m=0;m<8;m++){int s=0;for(int j=0;j<3;j++)s|=1<<L[2*j+(m>>j&1)];g[tidx.at(s)]+=__builtin_parity((unsigned)m)?-w:w;}}while(next_permutation(L.begin(),L.begin()+6));}
for(int e=0;e<21;e++){U64 sum=0;for(int t=0;t<35;t++)if(find(te[t],te[t]+3,e)!=te[t]+3)sum+=g[t];assert(sum==0);}
int ny[35]={};for(int j=0;j<462;j++){auto&r=rr[j];for(int t=0;t<35;t++)if(r.T[t])gg[j]+=g[t];if(r.type==5){int s=0;for(int i=0;i<7;i++)if(r.c[i]==0)s|=1<<i;int t=tidx.at(s);assert(gg[j]==-3*g[t]);ff[t][ny[t]++]=j;assert(code(r.T)==0);}if(r.type==6){assert(gg[j]==0&&code(r.T)==0);}if(r.type<=1)assert(gg[j]==0);}for(int n:ny)assert(n==4);}
void tabulate(int n){if(tabY==n)return;vector<pair<U64,U64>>().swap(tab);tabY=n;assert(n>=0&&n<=6);size_t nc=1;for(int j=1;j<=n;j++)nc=nc*(34+j)/j;tab.reserve(nc);auto addZ=[&](auto&&self,int j,int n,U64 h,U64 u)->void{if(!n){tab.push_back({h,u});return;}for(int k=j;k<35;k++)self(self,k,n-1,h-3*g[k],35*u+k);};addZ(addZ,0,n,0,0);assert(tab.size()==nc);sort(tab.begin(),tab.end());}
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
vector<pair<int,int>> atom;vector<int>arow[7][35];vector<array<int,35>>trmap;vector<int>orderAtoms;
void orientAll(int i,int last){
 if(i==(int)atom.size()){parityOrient();return;}
 auto [ty,t]=atom[i];auto const &ls=t<0?fam[ty]:arow[ty][t];
 for(int k=(i&&atom[i]==atom[i-1]?last:0);k<(int)ls.size();k++){int j=ls[k];selected.push_back(j);add(j,1);orientAll(i+1,k);add(j,-1);selected.pop_back();if(got)return;}
}
void preAtoms(){
 map<int,int>ids;for(int t=0;t<35;t++)ids[(1<<tc[t][0])|(1<<tc[t][1])|(1<<tc[t][2])]=t;
 for(int h=0;h<35;h++){B v;v.fill(1);for(int j:tc[h])v[j]=0;v[tc[h][0]]=-2;int j=idx.at(v);assert(rr[j].type==3);for(int g0=0;g0<5040;g0++){if(!h)trmap.emplace_back();int w=0;for(int k=0;k<7;k++)if(rr[act[g0][j]].c[k]<=0)w|=1<<k;trmap[g0][h]=ids.at(w);}}
 for(int j=0;j<462;j++){auto&t=rr[j];if(t.type==2||t.type==0||t.type==1||t.type==6||t.type==5){if(t.type!=5)assert(gg[j]==0&&code(t.T)==0);continue;}int w=0;for(int i=0;i<7;i++)if(t.c[i]<=0)w|=1<<i;int m=ids.at(w),a=t.type==3?-1:2;arow[t.type][m].push_back(j);I35 v=t.T;v[m]-=a;assert(code(v)==0&&gg[j]==U64(a)*g[m]);}
 for(int t:{3,4})for(auto &L:arow[t])assert(L.size()==3);
}
int largerY=0;vector<int>zpre;void checkleafPart(U64 key){auto it=lower_bound(tab.begin(),tab.end(),make_pair(key,U64(0)));if(it==tab.end()||it->first!=key)return;dT={};coT={};for(int t=0;t<35;t++)if(TT[t]){for(int i:tc[t])dT[i]+=TT[t];for(int e:te[t])coT[e]+=TT[t];}for(;it!=tab.end()&&it->first==key;it++){matched++;auto u=it->second;zz.assign(tabY,0);for(int j=tabY-1;j>=0;j--){zz[j]=u%35;u/=35;}assert(!u);if(!zpre.empty()&&!zz.empty()&&zpre.back()>zz.front())continue;zz.insert(zz.begin(),zpre.begin(),zpre.end());if(plantMode){if(zz==plantedZ&&equal(plantT.begin(),plantT.end(),TT))plantedMatched=true;continue;}
 orientAll(0,0);if(got)return;}}
void checkleaf(U64 target){leaf++;auto f=[&](auto&&self,int st,int n,U64 val)->void{if(!n){checkleafPart(val);return;}for(int j=st;j<35;j++){zpre.push_back(j);self(self,j,n-1,val+3*g[j]);zpre.pop_back();if(got)return;}};f(f,0,largerY,target);}
inline int distance(int q,int left){return dst[dst.size()==M?q:q+(left%3)*M];}
void targets(int j,int left,int q,U64 hash){if(got||distance(q,left)>left)return;if(!left){assert(q==0);checkleaf(hash);return;}for(int t=j;t<35;t++){int v=subcode(q,t);if(distance(v,left-1)>left-1)continue;TT[t]++;targets(t,left-1,v,hash+g[t]);TT[t]--;}}
void rareframe(){seen++;I35 D=tris;U64 r=0;for(int j:selected)r+=gg[j];for(int&u:D)u-=k;targets(0,T,code(D),-r);}
void rares(int pos,vector<int>const&G){if(got)return;if(pos==(int)ord.size()){rareframe();return;}int typ=ord[pos];int lo=pos&&ord[pos-1]==typ?selected.back():-1;for(int j:fam[typ])if(j>=lo){bool take=true;for(int g:G)if(act[g][j]<j){take=false;break;}if(!take)continue;vector<int>X;for(int g:G)if(act[g][j]==j)X.push_back(g);selected.push_back(j);add(j,1);rares(pos+1,X);add(j,-1);selected.pop_back();if(got)return;}}
void atomdfs(int i,vector<int>const&G){if(i==(int)orderAtoms.size()){seen++;I35 t;t.fill(-k);U64 hsh=0;for(auto [ty,v]:atom){int a=ty==3?-1:2;t[v]+=a;hsh+=U64(a)*g[v];}int old=atom.size();for(int j=0;j<cnt[2];j++)atom.push_back({2,-1});for(int j=0;j<cnt[0];j++)atom.push_back({0,-1});targets(0,T,code(t),-hsh);atom.resize(old);return;}
 int ty=orderAtoms[i],st=i&&ty==orderAtoms[i-1]?atom.back().second:0;for(int t=st;t<35;t++){bool ok=true;for(int x:G)if(trmap[x][t]<t){ok=false;break;}if(!ok)continue;vector<int>H;for(int x:G)if(trmap[x][t]==t)H.push_back(x);atom.push_back({ty,t});atomdfs(i+1,H);atom.pop_back();if(got)return;}}
void controltest(){plantMode=true;mt19937 ran(192841);for(int n=0;n<=3;n++)for(int j=0;j<6;j++){int len=2+j;tabulate(n);plantedZ.clear();for(int u=0;u<n;u++)plantedZ.push_back(ran()%35);sort(plantedZ.begin(),plantedZ.end());plantT={};for(int u=0;u<len;u++)plantT[ran()%35]++;U64 h=0;for(int z:plantedZ)h-=3*g[z];for(int t=0;t<35;t++)h-=g[t]*plantT[t];plantedMatched=false;targets(0,len,code(plantT),h);assert(plantedMatched);}cout<<"PASS 24 independent joint planted exact source/ternary placements of weight 2..7 with y=0..3"<<endl;plantMode=false;}
int main(int ac,char**av){assert(ac==4||ac==5);init();pre(av[2],av[3]);preAtoms();preSwap();if(ac==5)controltest();ifstream in(av[1]);while(in>>name>>k>>h){for(int&i:cnt)in>>i;assert(in);setup();ord.clear();for(int t:{2,4,3,0})for(int i=0;i<cnt[t];i++)ord.push_back(t);leaf=matched=oriented=validX=semivalid=parpass=0;largerY=max(0,cnt[5]-6);tabulate(min(6,cnt[5]));orderAtoms.clear();for(int ty:{4,3})for(int j=0;j<cnt[ty];j++)orderAtoms.push_back(ty);atomdfs(0,rootG);cout<<"COMPLETE "<<name<<' '<<(got?"YES":"NO")<<" P "<<P<<" T "<<T<<" frames "<<seen<<" syndrome defects "<<leaf<<" exact-hash hits "<<matched<<" orientations 2111 "<<oriented<<" semi "<<semivalid<<" parity "<<parpass<<" cut-graphs "<<validX<<" orientations "<<orient<<endl;}}
