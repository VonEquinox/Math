// k=22 adaptation of as-built S7 Walsh enumerator from the parallel cube6 branch; new symmetry reduction exhausts the six-unit defect budget.
// Independent, integer-only reconstruction of ALL possible upper (types 5, 41,
// 32 and 221) parts of a sharp 22-cover in dimension six. Unlike switch.py it
// reconstructs the switching class from degree TWO, not degree four. No solver,
// external data files or precomputed hypergraphs. C++17 standard library only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using u32=uint32_t;using ll=long long;
using Bv=array<int,7>;using W=array<int,64>;using G=array<int,7>;using R=vector<int>;
const int I7=127;int pop(int m){return __builtin_popcount((unsigned)m);}
vector<Bv> cols;map<Bv,int> colid;vector<int> split,walsh,edge,tr;int sr[128],wid[128],er[128];
vector<W> fw;vector<G> permutations7;vector<array<int,128>> pm;vector<vector<int>> pc;
array<u32,64> cuttable{};array<u32,128> induced{};array<int,21> emaskid{}; array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=15;int inputS=0,inputD=0;
void comp(int left,int i,Bv& b){
 if(i==6){b[i]=left;cols.push_back(b);return;}
 for(int a=0;a<=left;a++){b[i]=a;comp(left-a,i+1,b);}
}
void makemasks(int start,int n,int m,vector<int>& out){
 if(!n){out.push_back(m);return;}for(int j=start;j<7;j++)makemasks(j+1,n-1,m|(1<<j),out);
}
int mk(Bv b){return colid.at(b);}
void init(){
 Bv b{};comp(5,0,b);assert(cols.size()==462);
 for(int j=0;j<462;j++)colid[cols[j]]=j;
 for(int s:{1,2,3})makemasks(0,s,0,split);
 for(int s:{0,2,4,6})makemasks(0,s,0,walsh);
 makemasks(0,2,0,edge);makemasks(0,3,0,tr);
 for(int i=0;i<63;i++)sr[split[i]]=i;
 for(int i=0;i<64;i++)wid[walsh[i]]=i;
 for(int i=0;i<21;i++)er[edge[i]]=i;
 for(int j=0;j<21;j++)emaskid[j]=edge[j];for(int m=0;m<128;m++)for(int j=0;j<21;j++){if(m<64&&(pop(m&edge[j])&1))cuttable[m]|=1u<<j;if((edge[j]&m)==edge[j])induced[m]|=1u<<j;}
 // Direct incidence sum in 64 unordered bipartitions (the empty split is never hit).
 for(auto b:cols){W w{};int wt=0;for(int s:split){
  int tot=0;for(int i=0;i<7;i++)if(s>>i&1)tot+=b[i];
  if(tot!=pop(s)-1)continue;wt+=pop(s)==1?10:pop(s)==2?2:1;
  for(int h=0;h<64;h++)w[h]+=(pop(s&walsh[h])%2?-1:1);
 }assert(wt==60);fw.push_back(w);}
 for(int i=0;i<7;i++){
  Bv x{};x[i]=5;c5[i]=mk(x);
  for(int j=0;j<7;j++)if(i!=j){
   x={};x[i]=3;x[j]=2;c32[i][j]=mk(x);sorted32.push_back(mk(x));
   x={};x[i]=1;x[j]=4;c41[i][j]=mk(x);
  }
  for(int h:edge)if(!(h>>i&1)){
   x={};x[i]=1;for(int j=0;j<7;j++)if(h>>j&1)x[j]=2;c221[i].push_back(mk(x));
  }
 }
 G g={0,1,2,3,4,5,6};
 do{permutations7.push_back(g);array<int,128> m{};vector<int> cm;
 for(int a=0;a<128;a++)for(int i=0;i<7;i++)if(a>>i&1)m[a]|=1<<g[i];
 for(auto c:cols){Bv nc{};for(int i=0;i<7;i++)nc[g[i]]=c[i];cm.push_back(mk(nc));}
 pm.push_back(m);pc.push_back(cm);
 }while(next_permutation(g.begin(),g.end()));
}
// Each canonical label order sorts bidegrees (incidences in pairs, triples).
// Within a tie-block every relabeling is tested; sorted masks are then compared.
R canonical(const R& p){
 array<int,7> degree{};for(int x:p)for(int i=0;i<7;++i)if(split[x]&(1<<i))
 degree[i]+=pop(split[x])==1?512:pop(split[x])==2?32:1;
 G sortorder={0,1,2,3,4,5,6};stable_sort(sortorder.begin(),sortorder.end(),[&](int i,int j){return degree[i]<degree[j];});
 vector<pair<int,int>> groups;for(int i=0,j;i<7;i=j){j=i+1;while(j<7&&degree[sortorder[i]]==degree[sortorder[j]])++j;groups.push_back({i,j});}
 R best;auto rec=[&](auto&&self,int block)->void{
  if(block<(int)groups.size()){
   auto [i,j]=groups[block];sort(sortorder.begin()+i,sortorder.begin()+j);
   do self(self,block+1);while(next_permutation(sortorder.begin()+i,sortorder.begin()+j));return;
  }
  G g{};for(int i=0;i<7;++i)g[sortorder[i]]=i;
  R im;for(int r:p){int y=0;for(int z=split[r];z;z&=z-1)y|=1<<g[__builtin_ctz(z)];im.push_back(sr[y]);}sort(im.begin(),im.end());
  if(best.empty()||im<best)best=im;
 };
 rec(rec,0);return best;
}

// Compact cycle space of K7 represented by the 15 edges avoiding label 6.
// Even-degree condition uniquely recovers all six missing edge bits.
int eshort[21],triShort[128],allshort=(1<<15)-1;
array<int,1<<15> minEdge;
map<int,vector<unsigned char>> reachable;
void initPatterns(){int w=0;for(int i=0;i<21;i++)if(!(edge[i]&64))eshort[i]=1<<w++;
 for(int h:tr)for(int i=0;i<21;i++)if((h&edge[i])==edge[i])triShort[h]|=eshort[i];
 minEdge.fill(99);
 for(u32 x=0;x<(1u<<21);++x){int par=0,code=0;for(u32 z=x;z;z&=z-1){int i=__builtin_ctz(z);par^=edge[i];code^=eshort[i];}for(int i=0;i<21;i++)if(pop(par&edge[i])%2)code^=eshort[i];minEdge[code]=min(minEdge[code],pop(x));}
}
const vector<unsigned char>& filter(int Le,int Lo,int available){
 int key=((Le+1)*20+Lo+1)*128+available;auto it=reachable.find(key);if(it!=reachable.end())return it->second;
 vector<unsigned char> v(1<<15);for(int x=0;x<(1<<15);x++)v[x]=(Le>=0&&minEdge[x]<=Le&&(minEdge[x]%2==0))||(Lo>=0&&minEdge[x^allshort]<=Lo&&(minEdge[x^allshort]%2==1));
 // B_cur can be altered only by triangles entirely among remaining vertex labels;
 // saturate admissible parity vectors under that binary subspace.
 int bs[15]={};for(int t:tr)if((available&t)==t){int h=triShort[t],g=h;while(g){int u=__builtin_ctz(g);if(!bs[u]){bs[u]=g;for(int y=0;y<(1<<15);y++){unsigned char z=v[y]|v[y^h];v[y]=v[y^h]=z;}break;}g^=bs[u];}}
 return reachable.emplace(key,move(v)).first->second;
}
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;
 // Enumerate pair configurations up to label permutation; for each generate exact degree sequences
 // of the triple multiset from the necessary top Walsh residues BEFORE listing triples.
 initPatterns();for(int d=inputD;d<=inputD;++d){
  set<R> paircur={{}};if(inputS)paircur={{sr[1]}};for(int z=0;z<d;++z){set<R> next;for(auto&p:paircur)for(int e:edge){R t=p;t.push_back(sr[e]);next.insert(canonical(t));}paircur.swap(next);}
  set<R> all;ll labeled=0;
  int q=15-10*inputS-2*d,cap=(7*targetK+15-5*inputS-5*d)/30;
  for(const R&ep:paircur){
   Bv degP{};for(int r:ep)for(int i=0;i<7;++i)if(split[r]&(1<<i))degP[i]+=(pop(split[r])==1?-1:1);
   vector<int> sg;for(int g=0;g<5040;++g){R im;for(int r:ep)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(im==ep)sg.push_back(g);}
   set<Bv> allowed,deg_seen;
   Bv a{},tv{};
   auto fromA=[&](auto&&self,int h,int l)->void{
    if(h<7){for(int v=0;v<=l;++v){a[h]=v;self(self,h+1,l-v);}return;}
    for(int common=0;common<5;++common){
     auto degs=[&](auto&&rec,int ix,int sum)->void{
      if(ix==7){if(sum==3*q)allowed.insert(tv);return;}
      for(int t=((common-a[ix]+degP[ix])%5+5)%5;t<=q&&sum+t<=3*q;t+=5){tv[ix]=t;rec(rec,ix+1,sum+t);}
     };degs(degs,0,0);
    }
   };fromA(fromA,0,cap);
   for(auto&t:allowed){if(deg_seen.count(t))continue;
    vector<int> sgt;for(auto g:sg){Bv im{};for(int i=0;i<7;++i)im[permutations7[g][i]]=t[i];deg_seen.insert(im);if(im==t)sgt.push_back(g);}
    // Six-Walsh nonnegativity before generating any triple multigraph.
    Bv degs{};for(int i=0;i<7;i++)degs[i]=t[i]-degP[i];int kap=7*targetK+15-5*inputS-5*d;
    int Le=-1,Lo=-1;
    for(int rr=0;rr<5;rr++){Bv ax{};int A=0;for(int i=0;i<7;i++)A+=(ax[i]=((rr-degs[i])%5+5)%5);
     for(int B=0;30*A+35*B<=kap;B++){int rest=kap-30*A-35*B;if(rest%10)continue;
      int deficit=0;bool ok=true;for(int i=0;i<7;i++){int Fi=-targetK-inputS+d-q+2*degs[i];int val=-4*A-5*B-2*ax[i]-Fi;if(val%10){ok=false;break;}deficit+=max(0,-val/10);}if(!ok||deficit>B)continue;
      int l=B+rest/10;if(l%2)Lo=max(Lo,l);else Le=max(Le,l);
     }}if(max(Le,Lo)<0)continue;
    int pcod=0,pd=0;for(int j:ep){int m=split[j];if(pop(m)!=2)continue;pcod^=eshort[er[m]];pd^=m;}
    for(int j=0;j<21;j++)if(pop(pd&edge[j])%2)pcod^=eshort[j];
    if((1+d)%2)pcod^=allshort;
    R cur=ep;set<R> done;
    int parity=0;auto make=[&](auto&&rec,Bv demand)->void{int mask=0;for(int i=0;i<7;i++)if(demand[i])mask|=1<<i;if(!filter(Le,Lo,mask)[parity^pcod])return;
     int left=accumulate(demand.begin(),demand.end(),0)/3;int mx=*max_element(demand.begin(),demand.end());if(mx>left)return;
     if(!left){++labeled;R best,im;for(int g:sgt){im.clear();for(int r:cur)im.push_back(sr[pm[g][split[r]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}
       done.insert(best);return;}
     int v=-1;for(int i=0;i<7;++i)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
     vector<int> op;for(int h:tr)if(h&(1<<v)){bool ok=true;for(int i=0;i<7;++i)if((h&(1<<i))&&!demand[i])ok=false;if(ok)op.push_back(h);}
     auto stars=[&](auto&&choose,int st,Bv l)->void{if(!l[v]){rec(rec,l);return;}for(int j=st;j<(int)op.size();++j){auto a=l;bool ok=true;for(int i=0;i<7;++i)if(op[j]&(1<<i))if(--a[i]<0)ok=false;if(!ok)continue;cur.push_back(sr[op[j]]);parity^=triShort[op[j]];choose(choose,j,a);parity^=triShort[op[j]];cur.pop_back();}};
     stars(stars,0,demand);
    };
    make(make,t);
    // Distinct degree streams have already been quotiented by sg. Sort all image representatives in one common scheme for subsequent stability computation.
    for(auto&profile:done)ret.push_back({profile,0});
   }
  }
  cout<<"d="<<d<<" pair_orbits="<<paircur.size()<<" orbit_reps_after_mod5="<<ret.size()<<" raw_degree_constrained_profiles="<<labeled<<endl;
  for(auto&v:all)ret.push_back({v,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  Bv degree{};for(int row:p)for(int i=0;i<7;i++)if(split[row]>>i&1)degree[i]+=pop(split[row])==1?512:pop(split[row])==2?32:1;
  static map<Bv,vector<int>> sym;auto it=sym.find(degree);if(it==sym.end()){vector<int> c;for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(degree[i]!=degree[permutations7[g][i]]){ok=false;break;}if(ok)c.push_back(g);}it=sym.emplace(degree,move(c)).first;}
  for(int g:it->second){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}

 }
 W fwcols(const vector<int>&cs){W a{};for(int j:cs)for(int h=0;h<64;h++)a[h]+=fw[j][h];return a;}
 void finish(vector<int>& cs){
   ++raw;W a=fwcols(cs);for(int t:walsh)if(pop(t)==6)assert(a[wid[t]]==wtar[wid[t]]);
   for(int h=0;h<35;h++){int t=127^tr[h];int val=a[wid[t]]-wtar[wid[t]];if(val<0||val%8)return;ds[h]=val/8;}
   for(int h=0;h<21;h++){int t=edge[h];int val=a[wid[t]]-wtar[wid[t]];if(val%8)return;dp[h]=val/8;}
   // Necessary local capacity test exactly matching the optional high-level preprocessing.
   int ub[21];for(int i=0;i<21;i++){ub[i]=99;for(int s=0;s<35;s++)if((tr[s]&edge[i])==edge[i])ub[i]=min(ub[i],ds[s]);}
   for(int s=0;s<35;s++){int g=0;for(int i=0;i<21;i++)if((tr[s]&edge[i])==edge[i])g+=2*ub[i];if(ds[s]%3>g)return;}
   ++passed;vector<int> best,im;for(int g:Gid){im.clear();for(int j:cs)im.push_back(pc[g][j]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}finalset.insert(best);
 }
 int base221;vector<int> prefixGroup[7];set<vector<int>> orbit221[7];bool use221=false;
 bool keep221(int i,const vector<int>&cs){if(!use221||prefixGroup[i].size()<=1)return true;
  vector<int> best,im;for(int g:prefixGroup[i]){im.clear();for(int j=base221;j<(int)cs.size();j++)im.push_back(pc[g][cs[j]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}return orbit221[i].insert(best).second;}
 void start221(vector<int>&cs){int tot=accumulate(ones221.begin(),ones221.end(),0);use221=Gid.size()>1&&tot>1;base221=cs.size();
  if(use221){for(int i=0;i<7;i++){prefixGroup[i].clear();orbit221[i].clear();}vector<int> s0=cs;sort(s0.begin(),s0.end());int groups=0;for(int g:Gid){bool good=true;for(int i=0;i<7;i++)if(ones221[i]!=ones221[permutations7[g][i]])good=false;if(!good)continue;vector<int> im;for(int j:cs)im.push_back(pc[g][j]);sort(im.begin(),im.end());if(im!=s0)continue;groups++;
   for(int h=0;h<7;h++){bool ok=true;for(int i=0;i<=h;i++)if(ones221[i]&&permutations7[g][i]>h)ok=false;if(ok)prefixGroup[h].push_back(g);} }if(groups<=1)use221=false;}
  assign221(0,ones221[0],0,cs); }
 array<int,35> packcap;int emult[21],einq[21][5],bad221[462][8];bool packReady=false;
 void preparePacks(){if(packReady)return;packReady=true;for(int i=0;i<21;i++){int h=0;for(int r=0;r<35;r++)if((edge[i]&tr[r])==edge[i])einq[i][h++]=r;assert(h==5);}for(int k=0;k<7;k++)for(int j:c221[k]){int h=0;for(int r=0;r<35;r++)if(fw[j][wid[tr[r]^127]]==-4)bad221[j][h++]=r;assert(h==8);}}
 bool orientArcs(const vector<int>&es,int at,Bv& l,vector<int>& cs){if(at==(int)es.size())return true;int e=edge[es[at]],i=__builtin_ctz(e),j=__builtin_ctz(e^(1<<i));for(int a:{i,j}){if(l[a]==0)continue;int b=i+j-a;l[a]--;cs.push_back(c41[a][b]);if(orientArcs(es,at+1,l,cs))return true;cs.pop_back();l[a]++;}return false;}
 void doubles(int st,int left,vector<int>&cs){
   if(!left){int nt=cs.size();vector<int> es;for(int j=0;j<21;j++)for(int k=0;k<emult[j];k++)es.push_back(j);Bv l=ones;if(!orientArcs(es,0,l,cs))return;
    // The disjoint column expressions for every degree 0,2,4,6 character depend only on the undirected edge multigraph and its outdegree prescription; one realizing orientation suffices.
    start221(cs);cs.resize(nt);return;}
   for(int e=st;e<21;e++){bool ok=true;for(int r:einq[e])if(!packcap[r])ok=false;if(!ok)continue;emult[e]+=2;for(int r:einq[e])packcap[r]--;
    doubles(e,left-1,cs);emult[e]-=2;for(int r:einq[e])packcap[r]++;}
 }
 void undirected(const W&a,u32 beta,vector<int>&cs){preparePacks();for(int e=0;e<21;e++)emult[e]=(beta>>e)&1;
  for(int r=0;r<35;r++){int t=tr[r],v=a[wid[t^127]]-wtar[wid[t^127]];for(int i=0;i<7;i++)if(t>>i&1)v+=4*ones221[i]-2*ones[i];
   v-=4*__builtin_popcount(beta&induced[t]);if(v<0||v%8)return;packcap[r]=v/8;}
  int nm=accumulate(ones.begin(),ones.end(),0);doubles(0,(nm-pop(beta))/2,cs);}
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(!keep221(i,cs))return;if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){int v=c221[i][j];bool ok=true;for(int r:bad221[v])if(!packcap[r])ok=false;if(!ok)continue;for(int r:bad221[v])packcap[r]--;cs.push_back(v);assign221(i,left-1,j,cs);cs.pop_back();for(int r:bad221[v])packcap[r]++;}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)start221(cs);return;}
  int i=order[v];if(to==7){
    if(rem)return;u32 done=0;for(int h=0;h<v;h++)done|=1u<<er[(1<<i)|(1<<order[h])];if(beta&done)return;
    row41(v+1,0,v==6?0:ones[order[v+1]],beta,order,cs);return;
  }
  if(i==to){row41(v,to+1,rem,beta,order,cs);return;}
  int old=-1;for(int h=0;h<v;h++)if(order[h]==to)old=h;
  int e=er[(1<<i)|(1<<to)];
  for(int n=0;n<=rem;n++){
   if(old>=0&&((int(beta>>e)^n)&1))continue;
   for(int j=0;j<n;j++)cs.push_back(c41[i][to]);
   row41(v,to+1,rem-n,beta^((n&1)<<e),order,cs);for(int j=0;j<n;j++)cs.pop_back();
  }
 }
 vector<int> key(int g,u32 beta){vector<int> k(24,0);auto &pg=permutations7[g];
   for(int i=0;i<7;i++){k[pg[i]]=n5[i];k[7+pg[i]]=ones[i];k[14+pg[i]]=ones221[i];}
   for(int e=0;e<21;e++)if((beta>>e)&1)k[21]|=1u<<er[pm[g][edge[e]]];
   k[22]=sel32.size();vector<int> es;for(int j:sel32)es.push_back(pc[g][j]);sort(es.begin(),es.end());k.insert(k.end(),es.begin(),es.end());return k;
 }
 void switchpair(const W&a,vector<int>& cs){

  // Quartic-only reconstruction. For 4-system T and R=T^c a triple, the
  // parity of edges induced by R is c(T)+l(T)+N41. Signs apply to RAS
  // using the exact original F_T(a) of 5,32 columns and tail costs.
  int triNeed[128]={};const int n41=accumulate(ones.begin(),ones.end(),0);
  for(int r:tr){
   int t=127^r,sm=0,ls=0;for(int i=0;i<7;i++){if(r>>i&1)sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[t]]-a[wid[t]]-2*sm;if(residual%4)return;
   triNeed[r]=(residual/4+ls+n41)&1;
  }
  // Fix all edges incident to 7 as zero by switching; remaining graph is unique.
  u32 gamma=0;for(int e=0;e<21;e++)if(!(edge[e]&64) && triNeed[edge[e]|64])gamma|=1u<<e;
  for(int r:tr){int sum=0;for(int e=0;e<21;e++)if((edge[e]&r)==edge[e] && (gamma>>e&1))sum++;if((sum&1)!=triNeed[r])return;}
  int nm=accumulate(ones.begin(),ones.end(),0);
  for(int s=0;s<64;s++){
   u32 beta=gamma;for(int j=0;j<21;j++)if(pop(s&edge[j])&1)beta^=1u<<j;
   int m=pop(beta);if(m>nm || ((m^nm)&1))continue;
   // Necessary Hall inequality for one outgoing arc assigned to each odd undirected edge.
   bool ok=true;for(int mask=0;mask<128&&ok;mask++){
    int need=0,avail=0;for(int j=0;j<21;j++)if(((beta>>j)&1)&&(edge[j]&mask)==edge[j])need++;for(int i=0;i<7;i++)if(mask>>i&1)avail+=ones[i];if(need>avail)ok=false;
   }if(!ok)continue;
   // Optional quotient by already seen high-specification space under stabilizer.
   vector<int> kmin,kt;for(int g:Gid){kt=key(g,beta);if(kmin.empty()||kt<kmin)kmin=kt;}if(!preseen.insert(kmin).second)continue;++seenSwitch;
   array<int,7> order={0,1,2,3,4,5,6};stable_sort(order.begin(),order.end(),[&](int i,int j){return ones[i]<ones[j];});
   undirected(a,beta,cs);
  }
 }
 void sh(int v,const W&a,vector<int>&cs){if(v==7){switchpair(a,cs);return;}
  for(int h=0;2*h<=nd[v];h++){ones221[v]=h;ones[v]=nd[v]-2*h;sh(v+1,a,cs);}
 }
 void try32(int left,int last,vector<int>&cs){
  if(left){for(int j=last;j<42;j++){int col=sorted32[j];cs.push_back(col);sel32.push_back(col);try32(left-1,j,cs);sel32.pop_back();cs.pop_back();}return;}
  W a=fwcols(cs);for(int i=0;i<7;i++){int h=wid[127^(1<<i)];int z=a[h]-wtar[h];if(z<0||z%10)return;nd[i]=z/10;}
  sh(0,a,cs);
 }
 void visit5(int h,int left){
  if(h<7){for(int v=0;v<=left;v++){n5[h]=v;visit5(h+1,left-v);}return;}
  if(left)return;
  int nm=accumulate(n5.begin(),n5.end(),0);vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+15-5*inputS-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==2?-1:1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  // Since 30A<=120, every allowed count a_i is strictly below 5; all are therefore fixed by one residue.
  int cap=7*targetK+15-5*inputS-5*inputD;Bv v{};for(int x:p)for(int i=0;i<7;i++)if(split[x]>>i&1)v[i]+=pop(split[x])==2?-1:1;
  for(int r=0;r<5;r++){int A=0;for(int i=0;i<7;i++){n5[i]=((r-v[i])%5+5)%5;A+=n5[i];}if(30*A>cap)continue;vector<int> cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);for(int b=0;30*A+35*b<=cap;b++)if((cap-30*A-35*b)%10==0)try32(b,0,cs);}
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=7)return 2;string pre=av[1];inputS=atoi(av[2]);inputD=atoi(av[3]);int lo=atoi(av[5]),hi=atoi(av[6]);init();ifstream pat(av[4]);ofstream f(pre+"-lower.txt"),cs(pre+"-high.txt");string line;int count=0;while(getline(pat,line)){istringstream si(line);int i,v;si>>i;if(i<lo)continue;if(i>=hi)break;R p;while(si>>v)p.push_back(sr[v]);Cases h(i,p,f,cs);h.run();count++;if(count%1000==0){f.flush();cs.flush();}}cerr<<"checked="<<count<<endl;}
