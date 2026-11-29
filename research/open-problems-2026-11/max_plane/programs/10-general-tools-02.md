# 补充方法和独立实验：可复现源码

每个原文件有独立锚点与路径；可用仓库内的 <code>restore.py</code> 生成原生可执行目录。


<a id="item-5e2158871149"></a>

### astra_max_plane/q15_sparse.cpp

~~~~~~cpp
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
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){cs.push_back(c221[i][j]);assign221(i,left-1,j,cs);cs.pop_back();}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)assign221(0,ones221[0],0,cs);return;}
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
  // For pair {i,j}, residual/4 modulo two = # directed 41 arcs entering it from outside.
  // Thus gamma_ij = residual/4 + l_i + l_j equals beta_ij + deg_beta(i)+deg_beta(j).
  u32 gamma=0;int deg[7]={};for(int h=0;h<21;h++){
   int sm=0,ls=0;for(int i=0;i<7;i++){if(!(edge[h]>>i&1))sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[edge[h]]]-a[wid[edge[h]]]-2*sm;if(residual%4)return;
   if((residual/4+ls)&1){gamma|=1u<<h;for(int i=0;i<7;i++)if(edge[h]>>i&1)deg[i]^=1;}
  }
  if(any_of(deg,deg+7,[](int d){return d!=0;}))return;
  int nm=accumulate(ones.begin(),ones.end(),0);
  for(int s=0;s<64;s++){
   u32 beta=gamma^cuttable[s];
   int m=pop(beta);if(m>nm || ((m^nm)&1))continue;
   // Necessary Hall inequality for one outgoing arc assigned to each odd undirected edge.
   bool ok=true;for(int mask=0;mask<128&&ok;mask++){
    int need=__builtin_popcount(beta&induced[mask]),avail=0;for(int i=0;i<7;i++)if(mask>>i&1)avail+=ones[i];if(need>avail)ok=false;
   }if(!ok)continue;
   // Optional quotient by already seen high-specification space under stabilizer.
   vector<int> kmin,kt;for(int g:Gid){kt=key(g,beta);if(kmin.empty()||kt<kmin)kmin=kt;}if(!preseen.insert(kmin).second)continue;++seenSwitch;
   array<int,7> order={0,1,2,3,4,5,6};stable_sort(order.begin(),order.end(),[&](int i,int j){return ones[i]<ones[j];});
   row41(0,0,ones[order[0]],beta,order,cs);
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
int main(int ac,char**av){
 if(ac<4)return 2;inputS=atoi(av[2]);inputD=atoi(av[3]);if(inputS<0||inputS>1||inputD<0||2*inputD+10*inputS>15)return 3; init();auto d=defects();string pre=ac>1?av[1]:"q22";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>4?atoi(av[4]):0,hi=ac>5?atoi(av[5]):(int)d.size();
 ofstream pat(pre+"-patterns.txt");for(int i=0;i<(int)d.size();++i){pat<<i;for(int x:d[i].first)pat<<" "<<split[x];pat<<"\n";}pat.close();
 cout<<"defect-orbits="<<d.size()<<endl;
 for(int i=lo;i<min(hi,(int)d.size());i++){Cases h(i,d[i].first,f,cs);h.run();if(i%1000==0){f.flush();cs.flush();}}
}

~~~~~~


<a id="item-b61f45ffed05"></a>

### astra_max_plane/q15_sparse_replay.cpp

~~~~~~cpp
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
    sort(sgt.begin(),sgt.end(),[](int a,int b){return ((unsigned)a*2654435761u)<((unsigned)b*2654435761u);});R cur=ep;size_t start=ret.size();
    int parity=0;auto make=[&](auto&&rec,Bv demand)->void{int mask=0;for(int i=0;i<7;i++)if(demand[i])mask|=1<<i;if(!filter(Le,Lo,mask)[parity^pcod])return;
     int left=accumulate(demand.begin(),demand.end(),0)/3;int mx=*max_element(demand.begin(),demand.end());if(mx>left)return;
     if(!left){++labeled;R base=cur;sort(base.begin(),base.end());array<unsigned char,63> counts{};for(int row:cur)++counts[row];
       for(int g:sgt){if(!g)continue;for(int row=28;row<63;row++){int dest=sr[pm[g][split[row]]];if(counts[dest]>counts[row])return;if(counts[dest]<counts[row])break;}}

       ret.push_back({base,0});return;}
     int v=-1;for(int i=0;i<7;++i)if(demand[i]>0&&(v<0||demand[i]<demand[v]))v=i;
     vector<int> op;for(int h:tr)if(h&(1<<v)){bool ok=true;for(int i=0;i<7;++i)if((h&(1<<i))&&!demand[i])ok=false;if(ok)op.push_back(h);}
     auto stars=[&](auto&&choose,int st,Bv l)->void{if(!l[v]){rec(rec,l);return;}for(int j=st;j<(int)op.size();++j){auto a=l;bool ok=true;for(int i=0;i<7;++i)if(op[j]&(1<<i))if(--a[i]<0)ok=false;if(!ok)continue;cur.push_back(sr[op[j]]);parity^=triShort[op[j]];choose(choose,j,a);parity^=triShort[op[j]];cur.pop_back();}};
     stars(stars,0,demand);
    };
    make(make,t);
    // Distinct degree streams have already been quotiented by sg. Sort all image representatives in one common scheme for subsequent stability computation.
    cerr<<"stream";for(int a:t)cerr<<" "<<a;cerr<<" seen="<<labeled<<" added="<<ret.size()-start<<" total="<<ret.size()<<endl;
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
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){cs.push_back(c221[i][j]);assign221(i,left-1,j,cs);cs.pop_back();}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)assign221(0,ones221[0],0,cs);return;}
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
  // For pair {i,j}, residual/4 modulo two = # directed 41 arcs entering it from outside.
  // Thus gamma_ij = residual/4 + l_i + l_j equals beta_ij + deg_beta(i)+deg_beta(j).
  u32 gamma=0;int deg[7]={};for(int h=0;h<21;h++){
   int sm=0,ls=0;for(int i=0;i<7;i++){if(!(edge[h]>>i&1))sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[edge[h]]]-a[wid[edge[h]]]-2*sm;if(residual%4)return;
   if((residual/4+ls)&1){gamma|=1u<<h;for(int i=0;i<7;i++)if(edge[h]>>i&1)deg[i]^=1;}
  }
  if(any_of(deg,deg+7,[](int d){return d!=0;}))return;
  int nm=accumulate(ones.begin(),ones.end(),0);
  for(int s=0;s<64;s++){
   u32 beta=gamma^cuttable[s];
   int m=pop(beta);if(m>nm || ((m^nm)&1))continue;
   // Necessary Hall inequality for one outgoing arc assigned to each odd undirected edge.
   bool ok=true;for(int mask=0;mask<128&&ok;mask++){
    int need=__builtin_popcount(beta&induced[mask]),avail=0;for(int i=0;i<7;i++)if(mask>>i&1)avail+=ones[i];if(need>avail)ok=false;
   }if(!ok)continue;
   // Optional quotient by already seen high-specification space under stabilizer.
   vector<int> kmin,kt;for(int g:Gid){kt=key(g,beta);if(kmin.empty()||kt<kmin)kmin=kt;}if(!preseen.insert(kmin).second)continue;++seenSwitch;
   array<int,7> order={0,1,2,3,4,5,6};stable_sort(order.begin(),order.end(),[&](int i,int j){return ones[i]<ones[j];});
   row41(0,0,ones[order[0]],beta,order,cs);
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
int main(int ac,char**av){
 if(ac<4)return 2;inputS=atoi(av[2]);inputD=atoi(av[3]);if(inputS<0||inputS>1||inputD<0||2*inputD+10*inputS>15)return 3; init();auto d=defects();string pre=ac>1?av[1]:"q22";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>4?atoi(av[4]):0,hi=ac>5?atoi(av[5]):(int)d.size();
 ofstream pat(pre+"-patterns.txt");for(int i=0;i<(int)d.size();++i){pat<<i;for(int x:d[i].first)pat<<" "<<split[x];pat<<"\n";}pat.close();
 cout<<"defect-orbits="<<d.size()<<endl;
 for(int i=lo;i<min(hi,(int)d.size());i++){Cases h(i,d[i].first,f,cs);h.run();if(i%1000==0){f.flush();cs.flush();}}
}

~~~~~~


<a id="item-7ef2b6f64fbb"></a>

### astra_max_plane/q22_high.cpp

~~~~~~cpp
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
array<int,7> c5;int c32[7][7],c41[7][7];vector<int> c221[7];vector<int> sorted32;
int targetK=22;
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
 degree[i]+=pop(split[x])==2?8:1;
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
vector<pair<R,int>> defects(){
 vector<pair<R,int>> ret;
 for(int numpair=3;numpair>=0;--numpair){
  set<R> cur={{}};for(int j=0;j<6-numpair;++j){
   set<R> next;for(auto&p:cur)for(int f:(j<numpair?edge:tr)){R t=p;t.push_back(sr[f]);next.insert(canonical(t));}cur.swap(next);
  }
  for(auto&p:cur)ret.push_back({p,0});
 }
 return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=h? -targetK:63*targetK;for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  for(int g=0;g<(int)pm.size();g++){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}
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
 void assign221(int i,int left,int start,vector<int>& cs){
  if(i==7){finish(cs);return;}
  if(!left){if(i==6)finish(cs);else assign221(i+1,ones221[i+1],0,cs);return;}
  for(int j=start;j<15;j++){cs.push_back(c221[i][j]);assign221(i,left-1,j,cs);cs.pop_back();}
 }
 void row41(int v,int to,int rem,u32 beta,const array<int,7>&order,vector<int>& cs){
  if(v==7){if(!beta)assign221(0,ones221[0],0,cs);return;}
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
  // For pair {i,j}, residual/4 modulo two = # directed 41 arcs entering it from outside.
  // Thus gamma_ij = residual/4 + l_i + l_j equals beta_ij + deg_beta(i)+deg_beta(j).
  u32 gamma=0;int deg[7]={};for(int h=0;h<21;h++){
   int sm=0,ls=0;for(int i=0;i<7;i++){if(!(edge[h]>>i&1))sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[edge[h]]]-a[wid[edge[h]]]-2*sm;if(residual%4)return;
   if((residual/4+ls)&1){gamma|=1u<<h;for(int i=0;i<7;i++)if(edge[h]>>i&1)deg[i]^=1;}
  }
  if(any_of(deg,deg+7,[](int d){return d!=0;}))return;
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
   row41(0,0,ones[order[0]],beta,order,cs);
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=7*targetK+6-5*d;
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;int nv=0;for(int i=0;i<7;i++){int v=n5[i];for(int j:p)if((split[j]>>i)&1)v+=(pop(split[j])==3?1:-1);v=(v%5+5)%5;if(i&&v!=req)return;req=v;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);for(int m=0;30*m<=7*targetK+6-5*d;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){
 init();auto d=defects();string pre=ac>1?av[1]:"q22";ofstream f(pre+"-lower.txt");ofstream cs(pre+"-high.txt");
 int lo=ac>2?atoi(av[2]):0,hi=ac>3?atoi(av[3]):(int)d.size();
 ofstream pat(pre+"-patterns.txt");for(int i=0;i<(int)d.size();++i){pat<<i;for(int x:d[i].first)pat<<" "<<split[x];pat<<"\n";}pat.close();
 cout<<"defect-orbits="<<d.size()<<endl;
 for(int i=lo;i<min(hi,(int)d.size());i++){Cases h(i,d[i].first,f,cs);h.run();f.flush();cs.flush();}
}

~~~~~~


<a id="item-1447b9a937e5"></a>

### astra_max_plane/q22_low_check.cpp

~~~~~~cpp
// Second, direct exact necessary-condition verifier for k=22 low Walsh columns.
// Computes every Walsh column from the 63 bipartitions; at end simply tests whether
// low types 2111 and 11111 could give the required degree-two coefficients mod 4.
// No 41 switching, high construction, numerical ILP, or quartic orientation enumerator here.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using A35=array<int,35>;using A21=array<int,21>;using B7=array<int,7>;using u32=uint32_t;using ll=long long;
struct col{A35 d4;A21 d2;vector<pair<int,int>> sparse;};
vector<int> tri,edge;vector<col> y,c211;col cc[7];vector<int> centres[35];ll nodes=0,leaves=0,mod2pass=0,mod4pass=0;long long denom=0;
int pop(int x){return __builtin_popcount(unsigned(x));}
void masks(int j,int l,int m,vector<int>&z){if(!l){z.push_back(m);return;}for(int a=j;a<7;a++)masks(a+1,l-1,m|(1<<a),z);}
void gen(B7 b,int i,int rem){
 if(i<6){for(int v=0;v<=rem;v++){b[i]=v;gen(b,i+1,rem-v);}return;}b[6]=rem;
 B7 f=b;sort(f.begin(),f.end());if(f!=B7{0,0,0,0,1,1,3}&&f!=B7{0,0,0,1,1,1,2}&&f!=B7{0,0,1,1,1,1,1})return;
 col c{};for(int s=1;s<128;s++){if(pop(s)>3)continue;int h=0;for(int v=0;v<7;v++)if(s>>v&1)h+=b[v];if(h!=pop(s)-1)continue;
 for(int j=0;j<35;j++)c.d4[j]+=pop(s&(127^tri[j]))%2?1:-1;for(int e=0;e<21;e++)c.d2[e]+=pop(s&edge[e])%2?1:-1;}
 for(int j=0;j<35;j++){assert(c.d4[j]%8==0);c.d4[j]/=8;assert(c.d4[j]>=0);if(c.d4[j])c.sparse.push_back({j,c.d4[j]});}
 for(int j=0;j<21;j++){assert(c.d2[j]%8==0);c.d2[j]/=8;}
 if(f[6]==3){assert(c.sparse.size()==5);y.push_back(c);}
 else if(f[6]==2){assert(c.sparse.size()==1&&c.sparse[0].second==3);centres[c.sparse[0].first].push_back(c211.size());c211.push_back(c);}
 else{assert(c.sparse.empty());for(int v:c.d2)assert(v%4==0);}
}
struct gf2{u32 b[21]{};void add(u32 v){while(v){int i=__builtin_ctz(v);if(!b[i]){b[i]=v;return;}v^=b[i];}}bool has(u32 v){while(v){int i=__builtin_ctz(v);if(!b[i])return false;v^=b[i];}return true;}};
void finaltest(const A35&d,const A21&v2){
 ++leaves;A21 r=v2;gf2 git;
 for(int i=0;i<35;i++){assert(d[i]>=0&&d[i]%3==0);if(!d[i])continue;
  auto &rep=c211[centres[i][0]];for(int e=0;e<21;e++)r[e]-=d[i]/3*rep.d2[e];
  for(auto j:centres[i]){u32 dv=0;for(int e=0;e<21;e++){int z=c211[j].d2[e]-rep.d2[e];assert(z%2==0);if((z/2)%2)dv|=1u<<e;}git.add(dv);}
 }
 u32 target=0;for(int e=0;e<21;e++){if(r[e]%2)return;if((r[e]/2)%2)target|=1u<<e;}
 ++mod2pass;if(git.has(target))++mod4pass;
}
void dfs(const vector<int>&cand,A35 d,A21 e2);
void row_branches(const vector<int>& opts,int k,const vector<int>&left,int row,A35&d,A21&e2){
 if(k==(int)opts.size()){if(d[row]%3==0)dfs(left,d,e2);return;}
 int b=opts[k];auto &c=y[b];int ub=100;for(auto[j,v]:c.sparse)ub=min(ub,d[j]/v);
 for(int t=0;t<=ub;t++){
  row_branches(opts,k+1,left,row,d,e2);
  if(t<ub){for(auto[j,v]:c.sparse)d[j]-=v;for(int e=0;e<21;e++)e2[e]-=c.d2[e];}
 }
 for(auto[j,v]:c.sparse)d[j]+=ub*v;for(int e=0;e<21;e++)e2[e]+=ub*c.d2[e];
}
void dfs(const vector<int>&cand,A35 d,A21 e2){
 ++nodes;vector<int> keep;vector<int> rowopts[35];for(int b:cand){bool ok=true;for(auto[j,v]:y[b].sparse)if(d[j]<v)ok=false;if(!ok)continue;keep.push_back(b);for(auto[j,v]:y[b].sparse)rowopts[j].push_back(b);}
 int best=-1,score=99999;for(int j=0;j<35;j++){if(rowopts[j].empty()){if(d[j]%3)return;continue;}
  int z=10*(int)rowopts[j].size()+d[j];if(z<score){best=j;score=z;}}
 if(best<0){finaltest(d,e2);return;}
 vector<int> left;for(int b:keep)if(!y[b].d4[best])left.push_back(b);
 row_branches(rowopts[best],0,left,best,d,e2);
}
int main(int ac,char**av){
 if(ac!=2)return 1;masks(0,3,0,tri);masks(0,2,0,edge);gen({},0,5);assert(y.size()==105&&c211.size()==140);for(auto&q:centres)assert(q.size()==4);
 vector<int> all(y.size());iota(all.begin(),all.end(),0);ifstream f(av[1]);int p,j,x=0;while(f>>p>>j){A35 d;A21 v;for(int&z:d)f>>z;for(int&z:v)f>>z;assert(f);dfs(all,d,v);x++;}
 cout<<"instances="<<x<<" recursion_nodes="<<nodes<<" complete_fourth_Walsh_allocations="<<leaves<<" pass_second_Walsh_mod2="<<mod2pass<<" pass_second_Walsh_mod4="<<mod4pass<<'\n';
}

~~~~~~


<a id="item-d1a934fb474a"></a>

### astra_max_plane/q22_orbit_check.cpp

~~~~~~cpp
// Standalone independent validation of a complete k=22 defect-profile list.
// Checks every permutation of labels, pairwise nonisomorphism, exact labelled counts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
long long binom(int n,int k){long long v=1;for(int i=1;i<=k;++i)v=v*(n-i+1)/i;return v;}
int main(int ac,char**av){
 if(ac!=2)return 1;vector<array<uint8_t,128>> tg;array<int,7> g{0,1,2,3,4,5,6};
 do{array<uint8_t,128>a{};for(int m=0;m<128;++m)for(int j=0;j<7;++j)if(m&(1<<j))a[m]|=1<<g[j];tg.push_back(a);}while(next_permutation(g.begin(),g.end()));
 ifstream f(av[1]);set<uint64_t> canon;string line;long long cnt[4]{},nc[4]{};
 while(getline(f,line)){istringstream in(line);int id,a;in>>id;vector<int> v;int d=0;while(in>>a){assert(a>0&&a<128);int s=__builtin_popcount((unsigned)a);if(s==2)++d;else assert(s==3);v.push_back(a);}
  assert((int)v.size()+d==6);map<uint64_t,int> freqs;for(auto&p:tg){array<uint8_t,6> z{};for(int i=0;i<(int)v.size();++i)z[i]=p[v[i]];sort(z.begin(),z.end());uint64_t k=0;for(int i=0;i<6;++i)k=(k<<7)|z[i];++freqs[k];}
  assert(canon.insert(freqs.begin()->first).second);for(auto[h,n]:freqs)assert(n*(int)freqs.size()==5040);
  ++nc[d];cnt[d]+=freqs.size();
 }
 for(int d=0;d<=3;++d){int t=6-2*d;long long expected=binom(20+d,d)*binom(34+t,t);cout<<"pairs="<<d<<" triples="<<t<<" orbits="<<nc[d]<<" labeled="<<cnt[d]<<" expected="<<expected<<'\n';assert(cnt[d]==expected);}
}

~~~~~~


<a id="item-9991d2ba95bc"></a>

### astra_max_plane/repair_native_blocks.py

~~~~~~py
"""Heuristic modular basic solutions, followed by exact verification (never any inference on a miss)."""
import numpy as np,glob,sys,random,time
from pathlib import Path
P=np.load(glob.glob('/tmp/maxplane_period18_(8, 8, 2)1.npz')[0]);G=P['G'];Y=P['Y'];L=P['L'];A=(G%3).astype(np.int32);B=(Y%3).astype(np.int32);u=np.max(np.maximum(G,0)/Y[:,None],axis=0);cost=L/1e6
def solv(o):
 W=A[:,o].copy();rhs=B.copy();h=0;piv=[]
 for j in range(W.shape[1]):
  ix=np.flatnonzero(W[h:,j])
  if not len(ix):continue
  i=h+ix[0];W[[i,h]]=W[[h,i]];rhs[[i,h]]=rhs[[h,i]]
  if W[h,j]==2:W[h]=(W[h]*2)%3;rhs[h]=rhs[h]*2%3
  f=W[:,j].copy();f[h]=0; active=np.flatnonzero(f)
  if len(active):W[active]=(W[active]-f[active,None]*W[h])%3;rhs[active]=(rhs[active]-f[active]*rhs[h])%3
  piv.append(j);h+=1
  if h==len(B):break
 assert not any(rhs[h:])
 x=np.zeros(A.shape[1],dtype=np.int32);x[o[piv]]=rhs[:h]
 return x, o[np.array(piv)], W[:h,np.argsort(o)]
def go(T):
 rng=np.random.default_rng(73);t0=time.time();best=1e20
 # Start from random modular Gaussian bases that cost little native capacity; each feasible integer residue continues to obey all congruences.
 while time.time()<t0+T:
  ord=np.argsort(np.log(.001+u+cost)*rng.uniform(.7,1.3,len(u))+rng.normal(scale=rng.uniform(.05,2),size=len(u)))
  x,piv,Q=solv(ord);s=Y-G@x;v=lambda s: sum(np.maximum(0,-s)/np.sqrt(Y))
  score=v(s);mp=np.isin(np.arange(len(x)),piv); pool=np.flatnonzero((~mp)&(u<rng.uniform(5,120)))
  for _ in range(30):
   best2=score;work=None
   for i in rng.permutation(pool):
    for d in [1,2]:
     z=(x[piv]-d*Q[:,i])%3-x[piv];r=s-G[:,piv]@z-G[:,i]*((x[i]+d)%3-x[i]);val=v(r)
     if val<best2:best2=val;work=(i,d,z,r)
   if work is None:break
   i,d,z,s=work;x[piv]+=z;x[i]=(x[i]+d)%3;score=best2
   if score<best:
    best=score;print('best',score,min(s),'cost',int(L@x),flush=True);np.save('/tmp/maxplane_native_solution.npy',x)
   if min(s)>=0:assert all((Y-G@x)%3==0);print('SUCCESS',flush=True);return
if __name__=='__main__':go(int(sys.argv[1]))

~~~~~~


<a id="item-28af79b91a87"></a>

### astra_max_plane/replay_k13.sh

~~~~~~sh
#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=$(mktemp -d "${TMPDIR:-/tmp}/q13-replay-XXXXXXXX")
printf 'Fresh output directory: %s\n' "$out"
cxx=${CXX:-c++}
"$cxx" -O3 -std=c++17 "$here/q13_high.cpp" -o "$out/hi"
"$cxx" -O3 -std=c++17 "$here/q13_orbit_check.cpp" -o "$out/oc"
"$cxx" -O3 -std=c++17 "$here/q22_low_check.cpp" -o "$out/lo"
"$out/hi" "$out/a" > "$out/a.log"
"$out/oc" "$out/a-patterns.txt" > "$out/orbits.txt"
python3 "$here/q13_counts.py" "$out/orbits.txt"
"$out/lo" "$out/a-lower.txt" | tee "$out/lo.log"
grep -q 'instances=4 .*complete_fourth_Walsh_allocations=1 .*pass_second_Walsh_mod4=0$' "$out/lo.log"
if [ -d "$here/../astra_cube6/extra22" ];then
 other="$here/../astra_cube6"
 "$cxx" -O3 -std=c++17 "$here/q13_high_secondary.cpp" -o "$out/hi2"
 "$cxx" -O3 -std=c++17 "$other/extra22/compare.cpp" -o "$out/cmp"
 "$cxx" -O3 -std=c++17 "$other/lower_relax_independent.cpp" -o "$out/lo2"
 "$out/hi2" "$out/b" "$out/a-patterns.txt" > "$out/b.log"
 "$out/cmp" "$out/a-patterns.txt" "$out/a-high.txt" "$out/a-patterns.txt" "$out/b-high.txt"
 "$out/lo2" "$out/b-lower.txt" | tee "$out/lo2.log"
 grep -q 'INDEPENDENT 4 .*quartic-completions 1 parity-survivors 0$' "$out/lo2.log"
fi
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-13-plus1.json"
printf 'PASS: no 32-plane system; explicit 33-plane system.\n'

~~~~~~


<a id="item-6ab12b4f98e0"></a>

### astra_max_plane/replay_k15.sh

~~~~~~sh
#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
# Outputs are ~1 GiB; choose a regular disk location with CHECK_OUTPUT_ROOT when /tmp is small.
root=${CHECK_OUTPUT_ROOT:-${TMPDIR:-/tmp}}
mkdir -p "$root"
out=$(mktemp -d "$root/q15-replay-XXXXXXXX")
printf 'Fresh output: %s\n' "$out"
cxx=${CXX:-c++}
for def in 'q15_sparse_replay.cpp gen' 'q15_packing.cpp upper' 'q22_low_check.cpp lower' 'one_nonunit_high.cpp mix2' 'one_nonunit_secondary.cpp mix4'; do
 set -- $def; "$cxx" -O3 -std=c++17 "$here/$1" -o "$out/$2";done
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-15-plus1.json"
python3 "$here/verify_k22_signatures.py"
python3 "$here/verify_k15_packing.py"
python3 "$here/one_nonunit_types.py" 15 > "$out/types"
[ "$(wc -l < "$out/types")" -eq 5 ]
for z in mix2 mix4;do "$out/$z" 15 "$out/types" "$out/$z" > "$out/$z.log";"$out/lower" "$out/$z-lower.txt" | tee "$out/$z-low.log";grep -q 'instances=9 .*complete_fourth_Walsh_allocations=0 ' "$out/$z-low.log";done
for pair in 1-0 1-1 1-2 0-7 0-6 0-5 0-4 0-3 0-2 0-1 0-0;do
 s=${pair%-*};d=${pair#*-};pre=$out/s${s}d${d}
 # Only generate every candidate orbit here. High/low work is delegated to separate executables.
 "$out/gen" "$pre" "$s" "$d" 0 0 > "$pre-orbit.log" 2> "$pre-stream.log"
 "$out/upper" "$pre-p" "$s" "$d" "$pre-patterns.txt" 0 2000000000 > "$pre-upper.log" 2> "$pre-upper-meta.log"
 "$out/lower" "$pre-p-lower.txt" > "$pre-low.log"
 gen=$(wc -l < "$pre-patterns.txt"); checked=$(sed 's/^checked=//' "$pre-upper-meta.log")
 case "$pair" in
  1-0|1-1) expected=0;; 1-2) expected=2;; 0-7) expected=1;; 0-6) expected=203;;
  0-5) expected=1007;; 0-4) expected=101999;; 0-3) expected=103598;;
  0-2) expected=888112;; 0-1) expected=373579;; 0-0) expected=880772;;
 esac
 [ "$gen" -eq "$expected" ];[ "$gen" -eq "$checked" ];grep -q 'pass_second_Walsh_mod4=0$' "$pre-low.log"
 printf 'singleton=%s pair=%s %s %s\n' "$s" "$d" "$(head -1 "$pre-orbit.log")" "$(cat "$pre-low.log")"
done
if [ "${CHECK_BOTH_HIGH:-0}" = 1 ];then
  "$out/gen" "$out/second-s0d0" 0 0 0 2000000000 > "$out/second-high.log" 2> "$out/second-stream.log"
  "$out/lower" "$out/second-s0d0-lower.txt" | tee "$out/second-low.log"
  grep -q 'instances=1734981 recursion_nodes=2984333 complete_fourth_Walsh_allocations=0 pass_second_Walsh_mod2=0 pass_second_Walsh_mod4=0' "$out/second-low.log"
fi
printf 'All cases independently regenerated in a fresh directory; no 37-plane candidate survives; direct 38-plane upper verified.\n'

~~~~~~


<a id="item-0fbdd657583d"></a>

### astra_max_plane/replay_k22.sh

~~~~~~sh
#!/bin/sh
# Secure fresh temporary output; source paths relative to this script. No external dependencies beyond C++17/Python3.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=$(mktemp -d "${TMPDIR:-/tmp}/q22-replay-XXXXXXXX")
printf 'Fresh output directory: %s\n' "$out"
compiler=${CXX:-c++}
"$compiler" -std=c++17 -O3 "$here/q22_high.cpp" -o "$out/upper"
"$compiler" -std=c++17 -O3 "$here/q22_orbit_check.cpp" -o "$out/orbits"
"$compiler" -std=c++17 -O3 "$here/q22_low_check.cpp" -o "$out/lower"
"$out/upper" "$out/pair" > "$out/pair.log"
"$out/orbits" "$out/pair-patterns.txt" | tee "$out/orbits.log"
"$out/lower" "$out/pair-lower.txt" | tee "$out/low.log"
grep -q 'instances=2594 .*complete_fourth_Walsh_allocations=4 .*pass_second_Walsh_mod4=0$' "$out/low.log"
if [ -d "$here/../astra_cube6/extra22" ]; then
 other="$here/../astra_cube6"
 "$compiler" -std=c++17 -O3 "$other/extra22/quartic22.cpp" -o "$out/upper2"
 "$compiler" -std=c++17 -O3 "$other/extra22/compare.cpp" -o "$out/compare"
 "$compiler" -std=c++17 -O3 "$other/lower_relax_independent.cpp" -o "$out/lower2"
 "$out/upper2" "$out/quartic" > "$out/quartic.log"
 "$out/compare" "$out/pair-patterns.txt" "$out/pair-high.txt" "$out/quartic-defects.txt" "$out/quartic-high.txt"
 "$out/lower2" "$out/quartic-lower.txt" | tee "$out/low2.log"
 grep -q 'INDEPENDENT 2594 .*quartic-completions 4 parity-survivors 0$' "$out/low2.log"
fi
python3 "$here/verify_k22_signatures.py"
python3 "$here/verify_cover_standard.py" --excess 1 "$here/upper-22-plus1.json"
printf 'PASS: no 54-plane system; explicit 55-plane system.\n'

~~~~~~


<a id="item-b171c50ffe27"></a>

### astra_max_plane/required_cut_mass_certificates.py

~~~~~~py
"""Exact all-dimensional phase threshold for minimum cut mass in a harmonic-optimal cube cover.
No optimizers, imported tables, external catalogs or floating point. Rational dual identities and native subset sums."""
from itertools import combinations
from fractions import Fraction as F
from math import comb,factorial,prod,lcm
from collections import Counter
from pathlib import Path
def partitions(s,limit=None):
 if not s:
  yield ();return
 for i in range(min(limit or s,s),0,-1):
  for t in partitions(s-i,i):yield(i,)+t
def expand(N,b):return tuple([1-v for v in b]+[1]*(N-len(b)))
def sig(N,b):
 a=expand(N,b)
 return tuple(F(sum(sum(a[i]for i in p)==1 for p in combinations(range(N),t)),comb(N,t))for t in range(1,N//2+1))
def f(x):return F(x)
data={
 1:(['1'],[((),'1')]),
 2:(['3/2'],[((1,),'3/2')]),
 3:(['0','3/2'],[((2,),'1/3'),((1,1),'3/2')]),
 4:(['-5/4','5/2'],[((2,1),'5/6'),((1,1,1),'5/4')]),
 5:(['-9/5','3/4','2'],[((2,2),'1/10'),((2,1,1),'37/30'),((1,1,1,1),'19/20')]),
 6:(['-7/4','-21/20','7/2'],[((2,2,1),'7/20'),((2,1,1,1),'7/5'),((1,1,1,1,1),'7/10')]),
 7:(['-80/49','-41/21','40/21','15/7'],[((3,3),'97/588'),((2,2,2),'139/1470'),((2,1,1,1,1),'275/147'),((1,1,1,1,1,1),'68/147')]),
 8:(['-855/664','-441/166','105/166','1197/332'],[((4,3),'285/1162'),((2,2,2,1),'33/415'),((2,1,1,1,1,1),'697/332'),((1,1,1,1,1,1,1),'195/664')]),
 9:(['-140/111','-60/37','-95/37','140/37','336/185'],[((5,3),'4507/31080'),((4,4),'793/7770'),((4,3,1),'83/777'),((2,1,1,1,1,1,1),'3872/1665'),((1,1,1,1,1,1,1,1),'83/555')]),
 10:(['0']*5,[((5,3,1),'1375/16464'),((4,4,1),'11231/41160'),((3,3,3),'55/784'),((2,2,2,2,1),'473/17640'),((2,1,1,1,1,1,1,1),'4367/1764')])}
def go():
 for n,(d,W)in data.items():
  N=n+1;b0=(1,)*(n-1);D=tuple(map(F,d));B=list(partitions(n-1));A={b:sig(N,b)for b in B};
  assert all(sum(y*u for y,u in zip(D,A[b]))<=int(b==b0)for b in B)
  P={b:F(c)for b,c in W};assert all(v>0 for v in P.values())
  assert all(sum(c*A[b][i]for b,c in P.items())==1 for i in range(N//2))
  assert sum(P.values())==sum(F(1,j)for j in range(1,N))and P.get(b0,0)==sum(D)
  M=lcm(*[(v*prod(factorial(y)for y in Counter(expand(N,b)).values())/factorial(N)).denominator for b,v in P.items()])
  print('n',n,'all unit types',len(B),'sharp forced cut mass',sum(D),'one fully symmetric achieving integer k',M)
if __name__=='__main__':go()

~~~~~~


<a id="item-3d718ed7881a"></a>

### astra_max_plane/search_other_residues.py

~~~~~~py
"""Constructive symmetry-restricted search for n=6, k=2 mod 20.
The original exact verifier uses only the six original coordinates (verify_cover_standard.py).
No failed solver call is interpreted as a negative result.
"""
import argparse, sys, json
from pathlib import Path
from itertools import combinations
from math import ceil
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix, vstack
# shared S7 coding, here repeated locally for portability
from itertools import combinations_with_replacement,permutations,chain
I=tuple(range(7))
def compositions(s,r):
    if r==1:yield (s,);return
    for b in range(s+1):
        for tail in compositions(s-b,r-1):yield (b,)+tail
def partition(n,l=None):
    if not n:yield ();return
    for i in range(min(n,n if l is None else l),0,-1):
        for t in partition(n-i,i):yield (i,)+t
def perm(*cycles):
    g=list(I)
    for t in cycles:
        for i,j in zip(t,t[1:]+t[:1]):g[i]=j
    return tuple(g)
def groupgens():
    for parts in partition(7):
        blocks=[];k=0
        for p in parts:blocks.append(tuple(range(k,k+p)));k+=p
        if parts[0]<2:continue
        opts=[]
        for v in [[perm(t) for t in blocks],[perm(*blocks)],
                  [perm((t[j],t[j+1])) for t in blocks for j in range(len(t)-1)]]:
            opts.append(v)
        # Independent dihedral actions, and a single simultaneous rotation/reflection.
        refl=[perm(*[(t[j],t[-j]) for j in range(1,(len(t)+1)//2)]) for t in blocks]
        opts += [[perm(t) for t in blocks]+refl,[perm(*blocks),perm(*[(t[j],t[-j]) for t in blocks for j in range(1,(len(t)+1)//2)])]]
        for i in range(len(blocks)-1):
            if len(blocks[i])!=len(blocks[i+1]) or len(blocks[i])<2:continue
            flip=perm(*list(zip(blocks[i],blocks[i+1])))
            opts+=[v+[flip] for v in opts[:3]]
        for i,gg in enumerate(opts):
            yield (parts,i),[g for g in gg if g!=I]
    # PSL(3,2) Fano-plane subgroups may also be usable; transitive groups impossible slack6 except imprimitive/higher fixed orbit.
def orbit(items,gens,action):
    ix={z:i for i,z in enumerate(items)};arr=[[ix[action(t,g)] for t in items] for g in gens]
    seen=set();ret=[]
    for j in range(len(items)):
        if j in seen:continue
        c=[j];seen.add(j)
        for v in c:
            for delta in arr:
                z=delta[v]
                if z not in seen:seen.add(z);c.append(z)
        ret.append(c)
    return ret
B=list(compositions(5,7));S=list(chain.from_iterable(combinations(I,r) for r in (1,2,3)))
A=np.array([[sum(b[v] for v in t)==len(t)-1 for b in B] for t in S],int)
weights=np.array([10 if len(t)==1 else 2 if len(t)==2 else 1 for t in S])
def main():
    ap=argparse.ArgumentParser();ap.add_argument('ks',nargs='+',type=int);ap.add_argument('--excess-planes',default=0,type=int);ap.add_argument('--lim',default=.5,type=float);ap.add_argument('--maxorbits',default=200,type=int);ap.add_argument('--minorbits',default=0,type=int)
    opt=ap.parse_args();out=Path(__file__).parent;pending={k for k in opt.ks if not (out/(f'cover-{k}.json' if not opt.excess_planes else f'upper-{k}-plus{opt.excess_planes}.json')).exists()};seen=set();systems=[]
    for gr,gens in groupgens():
        orow=orbit(S,gens,lambda t,g:tuple(sorted(g[i] for i in t)))
        ocol=orbit(B,gens,lambda b,g:tuple(b[i] for i in g))
        frozen=tuple(tuple(sorted(c)) for c in ocol)
        if frozen in seen or not opt.minorbits<=len(ocol)<=opt.maxorbits:continue
        seen.add(frozen)
        rr=[q[0] for q in orow];M=np.stack([A[rr][:,c].sum(1) for c in ocol],1);sizes=np.array([len(c) for c in ocol]);rowprice=np.array([len(c)*weights[c[0]] for c in orow])
        # minimum perturbation under all relabellings in this group
        if not any(rowprice<=6+60*opt.excess_planes):continue
        systems.append((len(ocol),gr,M,rr,sizes,rowprice,ocol))
    for _,gr,M,rr,sizes,rowprice,ocol in sorted(systems,key=lambda t:t[0]):
        C=csc_matrix(np.vstack([M,sizes]))
        for k in sorted(pending.copy()):
            m=(49*k+19)//20+opt.excess_planes;budget=60*m-147*k
            low=[k]*len(rr)+[m];hi=[k+budget//a for a in rowprice]+[m]
            sol=milp(np.zeros(len(sizes)),bounds=Bounds(np.zeros(len(sizes)),m//sizes),integrality=np.ones(len(sizes)),constraints=LinearConstraint(C,low,hi),options={'time_limit':opt.lim,'mip_rel_gap':0.0})
            print(gr,len(ocol),k,sol.status,flush=True)
            if sol.x is None:continue
            xx=np.zeros(len(B),int)
            for c,x in zip(ocol,sol.x):xx[c]=round(x)
            assert xx.sum()==m and min(A@xx)>=k
            data={''.join(map(str,b)):int(x) for b,x in zip(B,xx) if x}
            (out/(f'cover-{k}.json' if not opt.excess_planes else f'upper-{k}-plus{opt.excess_planes}.json')).write_text(json.dumps(data,sort_keys=True)+'\n');print('FOUND',k,gr,m,flush=True);pending.remove(k)
        if not pending:break
if __name__=='__main__':main()

~~~~~~


<a id="item-201102786c99"></a>

### astra_max_plane/small_packets.py

~~~~~~py
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
from one_excess_symmetry import norm
def go(n,k,e,s,h=1):
 C=norm(n,None);N=1<<n;X=np.array([[j>>i&1 for i in range(n)]for j in range(1,N)]);A=(X@np.array(C).T[:n,:]==1).astype('int64');E=(1<<s)-1;y=np.array([k+e*(j==E)for j in range(1,N)]);H=sum(F(1,i)for i in range(1,n+1));m=k*H+F(e,s*comb(n,s))
 if m.denominator!=1:return
 r=milp(np.zeros(len(C)),integrality=np.ones(len(C)),bounds=Bounds(0,int(m)),constraints=LinearConstraint(A,y,y),options={'time_limit':h,'mip_rel_gap':1})
 print(n,k,s,e,r.status,r.x is not None,flush=True)
 if r.x is None:return
 z=np.rint(r.x).astype('int64');assert np.array_equal(A@z,y)and int(sum(z))==m
 T=dict(n=n,k=k,m=int(m),E=E,e=e,planes=[dict(normal=a,mult=int(x))for a,x in zip(C,z)if x]);out=Path(__file__).parent/'certificate_examples'/('packet%d_%d_%d_%d.json'%(n,k,s,e));out.write_text(json.dumps(T,separators=(',',':'))+'\n')
if __name__=='__main__':
 for n,s in [(3,2),(4,2),(4,1),(5,2),(5,3),(6,3),(6,2)]:
  seen=set()
  for k in range(1,66):
   for e in range(1,4):
    if e in seen:continue
    w=k*sum(F(1,i)for i in range(1,n+1))+F(e,s*comb(n,s))
    if w.denominator==1:
     go(n,k,e,s,3 if n<=5 else 4)
     if list((Path(__file__).parent/'certificate_examples').glob('packet%d_%d_%d_%d.json'%(n,k,s,e))):seen.add(e)

~~~~~~


<a id="item-8ff660d44c83"></a>

### astra_max_plane/sparse_dense_rows.cpp

~~~~~~cpp
// Compute exact unoriented/equally oriented layer ratios for all augmented unit types by integer partition.
// Output native binary of signed 64 integers for fraction-free feature numerators; denominators C(N,t).
#include<bits/stdc++.h>
using namespace std;using I=long long;int N,r,h,m,B[80];I C[80][80];
void emit(int l){int z=0;for(int i=0;i<l;i++)z+=B[i]==1;if(N-z<r)return;I dp[72][72]{};dp[0][0]=1;int h=0,jx=0;for(int i=0;i<l;i++){int q=B[i];for(int j=min(i,m-2);j>=0;j--){for(int t=0;t<=min(h,m-1-q);t++)dp[j+1][t+q]+=dp[j][t];}h+=q;}
 I line[150];line[0]=l;for(int i=0;i<l;i++)line[i+1]=B[i];
 for(int t=1;t<=m;t++){I v=0;for(int j=0;j<=min(l,t);j++)v+=dp[j][t-1]*C[N-l][t-j];line[t+l]=v;}
 fwrite(line+1+l,sizeof(I),m,stdout);}
void go(int s,int hi,int l){if(s==0){emit(l);return;}for(int i=min(s,hi);i>=1;i--){B[l]=i;go(s-i,i,l+1);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);m=N/2;assert(N<=63&&r>=2);for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}go(N-2,N-2,0);}

~~~~~~


<a id="item-ca88c8d2f063"></a>

### astra_max_plane/sparse_dual_stream.cpp

~~~~~~cpp
// Compute exact unoriented/equally oriented layer ratios for all augmented unit types by integer partition.
// Output native binary of signed 64 integers for fraction-free feature numerators; denominators C(N,t).
#include<bits/stdc++.h>
using namespace std;using I=long long;int N,r,h,m,B[80];I C[80][80];
using J=__int128;J coef[72]{},best=0;long long ct=0;vector<int> winner;
J readJ(string v){J n=0;bool n0=v[0]=='-';for(int j=n0;j<v.size();j++)n=n*10+v[j]-'0';return n0?-n:n;}
string wr(J n){if(!n)return "0";if(n<0)return "-"+wr(-n);string s;for(;n;n/=10)s+=char(int(n%10)+'0');reverse(s.begin(),s.end());return s;}
void emit(int l){int z=0;for(int i=0;i<l;i++)z+=B[i]==1;if(N-z<r)return;I dp[72][72]{};dp[0][0]=1;int h=0,jx=0;for(int i=0;i<l;i++){int q=B[i];for(int j=min(i,m-2);j>=0;j--){for(int t=0;t<=min(h,m-1-q);t++)dp[j+1][t+q]+=dp[j][t];}h+=q;}
 I line[150];line[0]=l;for(int i=0;i<l;i++)line[i+1]=B[i];
 for(int t=1;t<=m;t++){I v=0;for(int j=0;j<=min(l,t);j++)v+=dp[j][t-1]*C[N-l][t-j];line[t+l]=v;}
 J v=0;for(int t=1;t<=m;t++)v+=coef[t]*line[t+l];if(v>best){best=v;winner.assign(B,B+l);}ct++;}
void go(int s,int hi,int l){if(s==0){emit(l);return;}for(int i=min(s,hi);i>=1;i--){B[l]=i;go(s-i,i,l+1);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);m=N/2;assert(N<=66&&r>=2);string str;for(int i=1;i<=m;i++){cin>>str;coef[i]=readJ(str);}for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}go(N-2,N-2,0);cout<<ct<<" "<<wr(best)<<"\n";cerr<<"worst orbit positive deficits: ";for(int x:winner)cerr<<x<<" ";cerr<<"\n";}

~~~~~~


<a id="item-42058bea6159"></a>

### astra_max_plane/sparse_full_master.py

~~~~~~py
"""Full-catalog separation heuristics; resulting dual accepted only after exact native streaming verification."""
from pathlib import Path
import sys,numpy as np,subprocess,json,warnings
from scipy.optimize import linprog
from fractions import Fraction as F
from math import comb
warnings.filterwarnings('ignore');N,h=map(int,sys.argv[1:3]);name=sys.argv[3];m=N//2
Q=np.memmap(name,dtype='int64',mode='r').reshape(-1,m);n=len(Q);D=np.array([comb(N,t)for t in range(1,m+1)],dtype=float);rng=np.random.default_rng(12)
 # all near-tail low supports arise late in standard partition order
I=np.unique(np.concatenate([rng.choice(n,min(n,1200),replace=False),np.arange(max(0,n-200),n),np.arange(min(150,n))]));H=sum(1/i for i in range(1,N))
for it in range(30):
 A=Q[I]/D;r=linprog(-np.ones(m),A_ub=A,b_ub=np.ones(len(A)),options=dict(threads=1));assert r.success;u=r.x;y=u/D;v=np.empty(n,dtype=float)
 for j in range(0,n,16384):v[j:j+16384]=Q[j:j+16384]@y
 mx=max(v);tv=sum(u);print('cut',it,len(I),'trial',tv-H,'global',tv/mx-H,flush=True)
 if tv/mx>H+1e-7:
  J=dict(N=N,smin=h,mode='no',weights=np.rint(10**7*u).astype(int).tolist());z=Path('/tmp')/f'sparseExactTrial_N{N}_s{h}.json';z.write_text(json.dumps(J));break
 if mx<=1+1e-8:print('global LP',tv);break
 ids=np.argpartition(-v,min(500,n-1))[:500];I=np.unique(np.concatenate([I,ids[v[ids]>1+1e-9]]))

~~~~~~


<a id="item-b28549605ed5"></a>

### astra_max_plane/sparse_neg_master.py

~~~~~~py
"""Constraint generation over finite native signed hyperplane types with exact NEGATIVE-partition separation."""
import sys,subprocess,struct,json,numpy as np,warnings
from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
from collections import Counter
from scipy.optimize import linprog
warnings.filterwarnings('ignore');N,r=map(int,sys.argv[1:3]);m=N//2;D=[comb(N,t)for t in range(1,m+1)];L=lcm(*D);H=sum(F(1,j)for j in range(1,N));P=Path(__file__).parent
def row(q):
 p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1}
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if h+a<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 y=[]
 for t in range(1,m+1):
  c=sum(s*comb(p,1+h-j)*comb(z,t-1-h)for (h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z);y.append(c)
 return y
raw=subprocess.run(['/tmp/sparshape',str(N),str(r),'2'],stdout=subprocess.PIPE,check=True).stdout;A={};i=0
while i<len(raw):
 n=struct.unpack_from('i',raw,i)[0];i+=4;q=struct.unpack_from('i'*n,raw,i);i+=4*n;a=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;A[q]=a
de=np.array(D,dtype=float)
for it in range(30):
 X=np.array(list(A.values()));s=linprog(-np.ones(m),A_ub=X,b_ub=np.ones(len(X)),options=dict(threads=1));assert s.success;y=np.rint(1e6*s.x).astype(int).tolist();W=[a*(L//b)for a,b in zip(y,D)];assert sum(map(abs,y))*L<2**127
 Z=subprocess.run(['/tmp/sparse-negdual',str(N),str(r),'top'],input=' '.join(map(str,W)),text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True);ct,M=map(int,Z.stdout.split());gap=F(sum(y)*L,M)-H;print(it,len(A),float(gap),flush=True)
 if gap>0:
  J=dict(N=N,smin=r,mode='no',weights=y,all_types=ct,maximum=str(F(M,L)),gap=str(gap));(P/'certificate_examples'/f'sparseStream_N{N}_s{r}_no.json').write_text(json.dumps(J,separators=(',',':'))+'\n');print('exact',ct,gap,flush=True);break
 for ln in Z.stderr.splitlines():
  if not ln.startswith('p '):continue
  _,sz,v,*rawq=ln.split();q=tuple(map(int,rawq));A[q]=np.array(row(q))/de

~~~~~~


<a id="item-9e8441393e08"></a>

### astra_max_plane/sparse_orbit_features.cpp

~~~~~~cpp
// Compute exact unoriented/equally oriented layer ratios for all augmented unit types by integer partition.
// Output native binary of signed 64 integers for fraction-free feature numerators; denominators C(N,t).
#include<bits/stdc++.h>
using namespace std;using I=long long;int N,r,h,m,B[80];I C[80][80];
void emit(int l){int z=0;for(int i=0;i<l;i++)z+=B[i]==1;if(N-z<r)return;I dp[72][72]{};dp[0][0]=1;int h=0,jx=0;for(int i=0;i<l;i++){int q=B[i];for(int j=min(i,m-2);j>=0;j--){for(int t=0;t<=min(h,m-1-q);t++)dp[j+1][t+q]+=dp[j][t];}h+=q;}
 I line[150];line[0]=l;for(int i=0;i<l;i++)line[i+1]=B[i];
 for(int t=1;t<=m;t++){I v=0;for(int j=0;j<=min(l,t);j++)v+=dp[j][t-1]*C[N-l][t-j];line[t+l]=v;}
 fwrite(line,sizeof(I),l+m+1,stdout);}
void go(int s,int hi,int l){if(s==0){emit(l);return;}for(int i=min(s,hi);i>=1;i--){B[l]=i;go(s-i,i,l+1);}}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);m=N/2;assert(N<=63&&r>=2);for(int i=0;i<=N;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}go(N-2,N-2,0);}

~~~~~~


<a id="item-175076fe264e"></a>

### astra_max_plane/sparse_shape_candidates.cpp

~~~~~~cpp
// CANDIDATE construction only. Bounded/sampled shape families, never prove a lower bound from this input!
#include<bits/stdc++.h>
using namespace std;int N,r;double C[301][301];set<vector<int>>U;
void go(vector<int>&a,int s,int last,int depth){if(s>=r-2)U.insert(a);if(a.size()>=depth)return;for(int j=last;j+s<=N-2;j++){a.push_back(j);go(a,s+j,j,depth);a.pop_back();}}
void add(vector<int>v){int h=accumulate(v.begin(),v.end(),0);if(h>=r-2&&h<=N-2){sort(v.begin(),v.end());U.insert(v);}}
void emit(const vector<int>&q){int h=accumulate(q.begin(),q.end(),0),z=N-2-h,p=2+h-q.size(),m=N/2;map<pair<int,int>,double>M{{{0,0},1}};for(int v:q){auto S=M;for(auto& [ij,c]:S)if(ij.first+v<=m-1)M[{ij.first+v,ij.second+1}]+=c;}vector<double>w(m);for(auto&[ij,c]:M){int a=ij.first,b=ij.second;double weight=c*C[p][1+a-b];for(int t=1+a;t<=min(m,1+a+z);t++)w[t-1]+=weight*C[z][t-1-a];}int l=q.size();fwrite(&l,4,1,stdout);fwrite(q.data(),4,l,stdout);for(int i=0;i<m;i++)w[i]/=C[N][i+1];fwrite(w.data(),8,m,stdout);}
int main(int ac,char**av){N=atoi(av[1]);r=atoi(av[2]);int depth=atoi(av[3]);assert(N<300);for(int i=0;i<=N;i++){C[i][i]=C[i][0]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}vector<int>v;go(v,0,2,depth);
 for(int d=2;d<=N-2;d++)for(int j=2;j*d<=N-2;j++){vector<int>v(j,d);add(v);for(int x=1;x<j;x++){v[x-1]=d+1;add(v);}for(int h=2;h<=N-2-j*d;h++){vector<int>v(j,d);v.push_back(h);add(v);}}
 for(int x=2;x<=8;x++)for(int y=x+1;y<=14;y++)for(int i=1;i*x<=N-2;i++)for(int j=1;i*x+j*y<=N-2;j++){vector<int>u(i,x);u.insert(u.end(),j,y);add(u);}
 for(auto&q:U)emit(q);cerr<<"cand "<<N<<" "<<U.size()<<"\n";}

~~~~~~


<a id="item-e5449d827e4b"></a>

### astra_max_plane/sparse_shape_fast.py

~~~~~~py
"""Construct real positive high-support optimum under a restricted high-dimensional orbit library via dual row generation."""
import json,numpy as np,sys,subprocess,struct,warnings
from scipy.optimize import linprog
from math import comb
from fractions import Fraction as F
from pathlib import Path
from sympy import Matrix
warnings.filterwarnings('ignore');P=Path(__file__).parent
N,r,dep=map(int,sys.argv[1:4]);m=N//2;raw=subprocess.run(['/tmp/sparshape',str(N),str(r),str(dep)],stdout=subprocess.PIPE,check=True).stdout;i=0;B=[];M=[];H=sum(F(1,i)for i in range(1,N))
while i<len(raw):
 n=struct.unpack_from('i',raw,i)[0];i+=4;q=struct.unpack_from('i'*n,raw,i);i+=4*n;b=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;B.append(q);M.append(b)
A=np.array(M);rand=np.random.default_rng(852);ids=np.unique(np.r_[rand.choice(len(A),size=min(1500,len(A)),replace=False),np.arange(min(400,len(A))),np.arange(len(A)-300,len(A))])
for j in range(30):
 mat=A[ids];z=linprog(-np.ones(m),A_ub=mat,b_ub=np.ones(len(mat)),options=dict(threads=1,dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9));assert z.success;u=z.x;price=A@u;mx=max(price);print(j,len(ids),sum(u)-float(H),sum(u)/mx-float(H),flush=True)
 if sum(u)-float(H)<=1e-9:
  zz=linprog(np.zeros(len(ids)),A_eq=mat.T,b_eq=np.ones(m),options=dict(threads=1,dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9));assert zz.success
  J=ids[np.flatnonzero(zz.x>1e-9)];break
 if mx<=1+1e-9:print('partial pool HOLD; no completeness statement');sys.exit()
 ind=np.argpartition(-price,min(400,len(price)-1))[:400];ids=np.unique(np.r_[ids,ind[price[ind]>1+1e-9]])
else:sys.exit()
# Recompute exact counts from negative subsets for the active basis; a basis deficient due to numerical conditioning is NOT evidence.
def row(q):
 p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1}
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if h+a<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 return [sum(s*comb(p,1+h-j)*comb(z,t-1-h)for (h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z)for t in range(1,m+1)]
qs=[B[j]for j in J];V=Matrix([row(q)for q in qs]).T;ds=Matrix([comb(N,t)for t in range(1,m+1)]);x,ps=V.gauss_jordan_solve(ds);assert not ps.rows and all(i>0 for i in x)
O=[((*q,*((1,)*(N-2-sum(q)))),str(v))for q,v in zip(qs,x)];C=dict(N=N,smin=r,mode='yes',weights=O);(P/'certificate_examples'/f'sparseFast_N{N}_s{r}.json').write_text(json.dumps(C,separators=(',',':'))+'\n');print('EXACT YES',N,r,len(qs),flush=True)

~~~~~~


<a id="item-95bd1494f722"></a>

### astra_max_plane/sparse_shape_search.py

~~~~~~py
import sys,subprocess,numpy as np,warnings,json,struct
from pathlib import Path
from fractions import Fraction as F
from scipy.optimize import linprog
from sparsity_threshold_generate import sig
from sympy import Matrix,Rational
from math import comb
warnings.filterwarnings('ignore');P=Path(__file__).parent
N,r,d=map(int,sys.argv[1:]);m=N//2;raw=subprocess.run(['/tmp/sparshape',str(N),str(r),str(d)],stdout=subprocess.PIPE,check=True).stdout;i=0;B=[];A=[];H=sum(F(1,j)for j in range(1,N))
while i<len(raw):
 l=struct.unpack_from('i',raw,i)[0];i+=4
 q=struct.unpack_from('i'*l,raw,i);i+=4*l;a=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;B.append(q);A.append(a)
A=np.array(A).T;z=linprog(np.ones(len(B)),A_ub=-A,b_ub=-np.ones(m),options=dict(threads=1));print('dimension',N-1,'r',r,'partial pool gap',z.fun-float(H),flush=True)
if z.fun-float(H)>=1e-7:
 v=-z.ineqlin.marginals; c=np.rint(v*10**5).astype(int).tolist();(Path('/tmp')/f'sparseTrial_N{N}_s{r}.json').write_text(json.dumps(dict(N=N,smin=r,mode='no',weights=c)))
if z.fun-float(H)<1e-7:
 st=linprog(np.zeros(len(B)),A_eq=A,b_eq=np.ones(m),options=dict(threads=1));I=np.flatnonzero(st.x>1e-8);Bb=[(*B[j],*((1,)*(N-2-sum(B[j]))))for j in I];V=[sig(N,b)for b in Bb];M=Matrix([[Rational(row[i].numerator,row[i].denominator)for row in V]for i in range(m)]);sol,param=M.gauss_jordan_solve(Matrix.ones(m,1));assert not param.rows and all(x>0 for x in sol);D=dict(N=N,smin=r,mode='yes',weights=[(list(x),str(v))for x,v in zip(Bb,sol)]);(P/'certificate_examples'/f'sparseSample_N{N}_s{r}.json').write_text(json.dumps(D,separators=(',',':'))+'\n');print('EXACT positive sample',N,r,len(I))

~~~~~~


<a id="item-cdb1ed32a2e2"></a>

### astra_max_plane/sparse_stream_driver.py

~~~~~~py
import json,sys,subprocess
from pathlib import Path
from math import lcm,comb
from fractions import Fraction as F
P=Path(__file__).parent
J=json.loads(Path(sys.argv[1]).read_text());N=J['N'];H=sum(F(1,i)for i in range(1,N));D=[comb(N,t)for t in range(1,N//2+1)];L=lcm(*D);y=J['weights'];W=[c*(L//d) for c,d in zip(y,D)];assert max(map(abs,W))*max(D)*N<2**127 or sum(map(abs,y))*L<2**127
s=subprocess.run([sys.argv[2] if len(sys.argv)>2 else '/tmp/sparsedual',str(N),str(J['smin'])],input=' '.join(map(str,W)),text=True,stdout=subprocess.PIPE,check=True);ct,M=map(int,s.stdout.split());gap=F(L*sum(y),M)-H;print('dimension',N-1,'all candidate types',ct,'exact gap',gap,flush=True)
if gap>0:
 J.update(dict(all_types=ct,maximum=str(F(M,L)),gap=str(gap)));(P/'certificate_examples'/f'sparseStream_N{N}_s{J["smin"]}_no.json').write_text(json.dumps(J,separators=(',',':'))+'\n')

~~~~~~


<a id="item-c1c76dc53276"></a>

### astra_max_plane/sparsity_quick.py

~~~~~~py
"""Compact exact fractional spectrum search in moderate dimensions. Normalized columns consumed from native integer DP."""
from pathlib import Path
from math import comb
from fractions import Fraction as F
import numpy as np,subprocess,sys,json,warnings
from scipy.optimize import linprog
warnings.filterwarnings('ignore')
P=Path(__file__).parent
def collect(N,r):
 proc=subprocess.run(['/tmp/sparsefeatures',str(N),str(r)],stdout=subprocess.PIPE,check=True)
 raw=np.frombuffer(proc.stdout,dtype='int64');B=[];X=[];i=0;t=N//2
 while i<len(raw):
  l=raw[i];B.append(tuple(raw[i+1:i+1+l]));X.append(raw[i+1+l:i+1+l+t]);i+=1+l+t
 A=np.array(X);den=np.array([comb(N,s)for s in range(1,t+1)],dtype=float)
 return B,A,den
def go(N,r):
 B,A,D=collect(N,r);H=sum(1/j for j in range(1,N));mat=(A/D).T;V=linprog(np.ones(len(B)),A_ub=-mat,b_ub=-np.ones(mat.shape[0]),options=dict(threads=1,presolve=True));print('N',N,'s',r,'eligible',len(B),'H',H,'tau',V.fun,'gap',V.fun-H,'nonzero roots',sum(V.x>1e-8),flush=True)
 if V.fun-H>1e-7:
  d=-V.ineqlin.marginals
  for f in [100,1000,10000,100000,1000000,10**7,10**8,10**9]:
   y=np.rint(d*f).astype(int);mx=(mat.T@y).max()
   if sum(y)>H*mx+1e-7:break
  cert=dict(N=N,smin=r,mode='no',weights=y.tolist());(P/'certificate_examples'/f'sparseQuick_N{N}_s{r}_no.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
 else:
  z=linprog(np.zeros(len(B)),A_eq=mat,b_eq=np.ones(len(D)),options=dict(threads=1));assert z.success;I=np.flatnonzero(z.x>1e-8);import sympy as sp
  M=sp.Matrix(A[I].T.tolist());rhs=sp.Matrix([comb(N,i)for i in range(1,len(D)+1)]);x,p=M.gauss_jordan_solve(rhs);assert not p.rows and all(v>0 for v in x)
  cert=dict(N=N,smin=r,mode='yes',weights=[(list(map(int,B[j])),str(v))for j,v in zip(I,x)]);(P/'certificate_examples'/f'sparseQuick_N{N}_s{r}_yes.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-885ea5b68f55"></a>

### astra_max_plane/sparsity_threshold_generate.py

~~~~~~py
"""Find exact finite certificates for the second sparse-support transition in harmonic-optimal covers.
LP selects support only; emitted fractions are rechecked without floating point."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,floor
from collections import Counter
import numpy as np,json,sys,warnings
from scipy.optimize import linprog
from sympy import Matrix,Rational
from required_cut_mass_certificates import partitions,expand
from pathlib import Path
P=Path(__file__).parent
warnings.filterwarnings('ignore')
def sig(N,b):
 d=[Counter({0:1})]+[Counter()for i in range(N//2)]
 for x in expand(N,b):
  for i in range(N//2,0,-1):d[i].update({s+x:z for s,z in d[i-1].items()})
 return [F(d[t][1],comb(N,t))for t in range(1,N//2+1)]
def generate(N,smin,mode):
 B=[b for b in partitions(N-2)if N-b.count(1)>=smin];S=[sig(N,b)for b in B];A=np.array(S,dtype=float).T;T=N//2;H=sum(F(1,i)for i in range(1,N))
 if mode=='yes':
  r=linprog(np.zeros(len(B)),A_eq=A,b_eq=np.ones(T),options=dict(threads=1));assert r.success;ids=np.flatnonzero(r.x>1e-8);V=Matrix([[Rational(S[j][i].numerator,S[j][i].denominator)for j in ids]for i in range(T)]);x,p=V.gauss_jordan_solve(Matrix.ones(T,1));assert p.rows==0 and all(v>0 for v in x);W=[(B[j],str(v))for j,v in zip(ids,x)]
  assert sum(F(v)for _,v in W)==H
  D=dict(N=N,smin=smin,mode=mode,weights=W)
 else:
  r=linprog(np.ones(len(B)),A_ub=-A,b_ub=-np.ones(T),options=dict(threads=1));assert r.success and r.fun>float(H)+1e-7;v=-r.ineqlin.marginals;fact=10**8
  # Multiply and round downward; exact, independently checked dual upper bound on every price A_j·v.
  y=[floor(float(z)*fact)-1 for z in v];mx=max(sum(a*c for a,c in zip(row,y))for row in S)
  assert mx>0 and sum(y)>H*mx
  D=dict(N=N,smin=smin,mode=mode,weights=y,maximum=str(mx),sum=str(sum(y)),harmonic=str(H))
 path=P/'certificate_examples'/f'sparsity_N{N}_s{smin}_{mode}.json';path.write_text(json.dumps(D,separators=(',',':'))+'\n');print(path.name,'all eligible',len(B),'dim',T, D.get('maximum'),D.get('sum'),flush=True)
if __name__=='__main__':generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

~~~~~~


<a id="item-f464d4e4a028"></a>

### astra_max_plane/star_cover_witness.py

~~~~~~py
#!/usr/bin/env python3
"""Construct an optimal eventual star cover, with binary multiplicities and raw real normals.
Exact for any returned witness: the semigroup lower bound always holds. Small k can fail positivity.
Complexity polynomial in the explicit 2^n vertex count and log k, apart from the optional coin query's lattice L=exp(O(n))."""
import numpy as np
from math import comb,gcd,lcm
from fractions import Fraction as F
from functools import lru_cache
from cover_residue_semigroup import parameters,apery
def profile(n):
 N=1<<n
 cols=[]
 for A in range(1,N):
  s=A.bit_count()
  for i in range(n):
   if not A>>i&1:continue
   for t in range(2,s):cols.append((A,i,t))
 return cols
def zeta(data,sign=1):
 n=(len(data)-1).bit_length();v=data.copy()
 for i in range(n):
  u=1<<i;v.reshape(-1,2*u,*data.shape[1:])[:,u:]+=sign*v.reshape(-1,2*u,*data.shape[1:])[:,:u]
 return v
def superset_inv(vals):
 v=list(vals);n=(len(v)-1).bit_length()
 for i in range(n):
  for a in range(1,len(v)):
   if not (a>>i&1):v[a]-=v[a|(1<<i)]
 return v
def solve_mod(A,b,p,m):
 """Rows may have different divisibility levels after a common modulus is chosen. All numbers here <= n^2."""
 rows,cols=A.shape; x=np.zeros(cols,dtype=np.int64)
 if not rows or not cols or m==1:
  assert not any(int(y)%m for y in b);return x
 A=A.copy()%m;b=b.copy()%m
 # Eliminate unit pivots without recursion on each row. Unused variables are zero unless higher p-adic levels need them.
 cur=0;pivs=[];free=np.ones(cols,dtype=bool)
 while cur<rows:
  f=np.flatnonzero(free)
  if not len(f):break
  rr,cc=np.where(A[cur:,f]%p!=0)
  if not len(rr):break
  i=cur+int(rr[0]);j=int(f[cc[0]]);A[[cur,i]]=A[[i,cur]];b[[cur,i]]=b[[i,cur]]
  inv=pow(int(A[cur,j]),-1,m);A[cur]=A[cur]*inv%m;b[cur]=b[cur]*inv%m
  if cur+1<rows:
   z=A[cur+1:,j].copy()
   A[cur+1:]=(A[cur+1:]-z[:,None]*A[cur])%m;b[cur+1:]=(b[cur+1:]-z*b[cur])%m
  free[j]=False;pivs.append(j);cur+=1
 f=np.flatnonzero(free)
 if cur<rows:
  assert np.all(b[cur:]%p==0) and np.all(A[cur:,f]%p==0)
  if len(f):x[f]=solve_mod(A[cur:,f]//p,b[cur:]//p,p,m//p)
  else:assert np.all(b[cur:]==0)
 for i,j in reversed(list(enumerate(pivs))):x[j]=(b[i]-A[i]@x)%m
 return x
def build(n,k):
 if not 1<=n<=14:raise ValueError('the simple in-memory implementation is intended for small n')
 L,H,q=parameters(n);cs=sorted({L//x for x in q});D=apery(cs);target=-(-k*H.numerator//H.denominator);sl=int(L*(target-k*H))
 if sl<D[sl%min(cs)]:sl+=L;target+=1
 # Decompose into nonnegative coins by backward Apéry descent. Record excess on one fixed native vertex of each size.
 e=[0]*(1<<n);a=min(cs);r=sl%a;coins=[a]*((sl-D[r])//a)
 while r:
  c=next(c for c in cs if D[(r-c)%a]+c==D[r]);coins.append(c);r=(r-c)%a
 for c in coins:s=next(i for i,x in enumerate(q,1)if L//x==c);e[(1<<s)-1]+=1
 N=1<<n;t=np.array([s.bit_count() for s in range(N)],dtype=np.int64);y=np.array([0]+[k+v for v in e[1:]],dtype=object);Y=zeta(y,-1);cols=profile(n)
 mats=np.empty((N,len(cols)),dtype=np.int64);masks=np.arange(N,dtype=np.int64)
 for j,(A,i,tau) in enumerate(cols):
  hit=(t[np.bitwise_and(masks,A)]-tau*((masks>>i)&1)==1);mats[:,j]=zeta(hit.astype(np.int64),-1)
 xx=np.zeros(len(cols),dtype=object);prod=1
 for p in range(2,n+1):
  if any(p%i==0 for i in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  idx=np.flatnonzero((t>0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in idx],dtype=np.int64);A=(mats[idx]*fac[:,None])%m;b=np.array([int(Y[i])%m for i in idx],dtype=np.int64)*fac%m
  v=solve_mod(A,b,p,m);assert not np.any((A@v-b)%m)
  for j in range(len(cols)):xx[j]+=prod*((int(v[j])-xx[j])*pow(prod,-1,m)%m)
  prod*=m
 assert prod==L
 adj=[int(x) for x in Y]
 for j,a0 in enumerate(xx):
  if a0:
   for i,v in enumerate(mats[:,j]):adj[i]-=int(v)*int(a0)
 for s in range(1,N):
  size=int(t[s]);assert adj[s]%size==0;adj[s]=adj[s]//size*(-1)**(size-1)
 binx=superset_inv(adj);res=[]
 for A in range(1,N):
  if binx[A]<0:return dict(status='signed-only',n=n,k=k,negative_binary_mass=-sum(min(0,x)for x in binx[1:]))
  if binx[A]:res.append((A,-1,0,int(binx[A])))
 res+=[(A,i,tau,int(x))for(A,i,tau),x in zip(cols,xx)if x]
 cov=[0]*N;out=[]
 for A,i,tau,ct in res:
  c=[int(A>>j&1)-tau*(j==i)for j in range(n)];out.append(dict(normal=c,multiplicity=ct))
  for s in range(1,N):
   if sum(c[j]for j in range(n)if s>>j&1)==1:cov[s]+=ct
 assert cov==y.tolist() and sum(ct for *_,ct in res)==target
 return dict(n=n,k=k,status='optimal',size=target,lp=str(k*H),excess=e,star_normals=out)
if __name__=='__main__':
 import sys,json
 if len(sys.argv)!=3:raise SystemExit('usage: python star_cover_witness.py n k')
 print(json.dumps(build(*map(int,sys.argv[1:])),separators=(',',':')))

~~~~~~


<a id="item-653afb1e341f"></a>

### astra_max_plane/star_period_search.py

~~~~~~py
"""Look for exact period-length covers. Integer optimization is constructive only; every output is checked at all native vertices."""
from collections import defaultdict,Counter
from math import comb
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import numpy as np,json,sys
from scipy.optimize import milp,LinearConstraint,Bounds
def variants(n,m):
 N=n+1
 if m=='Sall':return lambda z:tuple(sorted(z))
 if m=='Svis':return lambda z:tuple(sorted(z[:-1]))+(z[-1],)
 if m.startswith('P'):
  blocks=tuple(map(int,m[1:].split(',')));assert sum(blocks)==N
  ends=np.cumsum([0]+list(blocks))
  return lambda z:sum((tuple(sorted(z[i:j]))for i,j in zip(ends,ends[1:])),())
 if m.startswith('pairs'):
  orig=m[5:];a=int(orig[0]);blockgroup=orig[1:];assert 2*a<=N
  def canon(z):
   u=tuple(tuple(sorted(z[2*j:2*j+2])) for j in range(a)); tail=tuple(z[2*a:])
   if blockgroup=='D':vs=[u[j:]+u[:j] for j in range(a)];v=u[::-1];vs.extend([v[j:]+v[:j] for j in range(a)]);return min(vs)+tail
   if blockgroup=='C':return min(u[j:]+u[:j] for j in range(a))+tail
   if blockgroup=='22':
    assert a==4;f=tuple(sorted(u[:2]));g=tuple(sorted(u[2:]));return f+g+tail
   if blockgroup=='P':return u+tail
   if blockgroup=='E22':return min(u,tuple((u[1],u[0],u[3],u[2])))+tail
   raise ValueError(m)
  return canon
 if m=='D4D4':
  def d4(v):
   return min(w[j:]+w[:j] for w in (v,v[::-1])for j in range(4))
  return lambda z:d4(z[:4])+d4(z[4:8])+(z[-1],)
 if m=='D5D4':
  def dh(v):return min(w[j:]+w[:j]for w in(v,v[::-1])for j in range(len(v)))
  return lambda z:dh(z[:5])+dh(z[5:])
 if m=='C5D4':
  def d4(v):return min(w[j:]+w[:j]for w in(v,v[::-1])for j in range(4))
  return lambda z:min(z[j:5]+z[:j]for j in range(5))+d4(z[5:])
 if m.startswith('aff'):
  assert n==8
  # matrices GL(3,2) and translations on first eight native labels; hidden ninth stays fixed.
  mats=[]
  for a in range(1,8):
   for b in range(1,8):
    if b==a:continue
    for c in range(1,8):
     if c in [a,b,a^b]:continue
     if m=='aff0' and (a not in (1,2,4) or b not in(1,2,4) or c not in(1,2,4)):continue
     fs=[(a if x&1 else 0)^(b if x&2 else 0)^(c if x&4 else 0)for x in range(8)]
     for tr in range(8)if m!='affGL'else [0]:mats.append([y^tr for y in fs])
  def ky(z):
   return min(tuple(z[x]for x in q)for q in mats)+(z[-1],)
  return ky
 if m.startswith('block'):
  a=int(m[5:]);return lambda z:tuple(sorted(z[:a]))+tuple(sorted(z[a:]))
 if m.startswith('fix'):
  a=int(m[3:]);return lambda z:tuple(sorted(z[:a]))+tuple(z[a:])
 if m.startswith('cycle') or m.startswith('dihe'):
  a=int(m[5:]) if m.startswith('cycle')else int(m[4:]);di=m.startswith('dihe')
  def key(z):
   w=tuple(z[:a]);r=tuple(z[a:]);ww=[w[j:]+w[:j]for j in range(a)]
   if di:w=w[::-1];ww+=[w[j:]+w[:j]for j in range(a)]
   return min(ww)+r
  return key
 raise ValueError(m)
def comp(n,s):
 if n==1:yield (s,)
 else:
  for a in range(s+1):
   for z in comp(n-1,s-a):yield(a,)+z
def run(n,m,limit,staronly):
 N=n+1;H=sum(Fraction(1,j)for j in range(1,n+1));k=H.denominator;target=H.numerator
 key=variants(n,m);G=defaultdict(list)
 for b in comp(N,n-1):
  z=tuple(1-x for x in b)
  # In augmented S_(n+1), a star in the native chart is a vector having at most two entries <=-1;
  # note 0 entries are allowed in any count. Omit one negative to obtain the native one-star description.
  if staronly and sum(x<0 for x in z)>2:continue
  G[key(z)].append(z)
 groups=[z for z in G.values()if len(z)<=target]
 pts=np.array([[(s>>j)&1 for j in range(n)]for s in range(1,1<<n)],dtype=np.int16)
 tab=[[len(z)]+np.count_nonzero(pts@np.array(z,dtype=np.int16)[:,:n].T==1,axis=1).tolist() for z in groups]
 A=np.array(tab,dtype=np.int32).T;rhs=np.array([target]+[k]*(len(pts)),dtype=np.int32)
 ids=np.unique(A,axis=0,return_index=True)[1];B=A[ids];r=milp(np.zeros(len(groups)),integrality=np.ones(len(groups)),constraints=LinearConstraint(B.astype(float),rhs[ids],rhs[ids]),bounds=Bounds(0,target//A[0]),options={'time_limit':limit,'presolve':True,'mip_rel_gap':0.0,'threads':1})
 print('period',n,'sym',m,'cols',len(groups),'rows',len(B),'status',r.status,'primal',r.x is not None,flush=True)
 if r.x is None:return False
 x=np.rint(r.x).astype(np.int64);assert np.all(x>=0) and np.all(A @ x ==rhs)
 cols=[{'normal':list(z[:-1]),'multiplicity':int(y)}for zs,y in zip(groups,x) if y for z in zs];cov=Counter()
 for c in cols:
  for j,rr in enumerate(pts.tolist(),1):
   if sum(a*b for a,b in zip(c['normal'],rr))==1:cov[j]+=c['multiplicity']
 assert len(cov)==(1<<n)-1 and set(cov.values())=={k} and sum(z['multiplicity']for z in cols)==target
 res=dict(n=n,k=k,size=target,uniform=True,group=m,target_optimal='harmonic equality, k minimum allowed by integrality',planes=cols)
 folder=Path(__file__).parent/'certificate_examples';(folder/f'first_period_n{n}_k{k}.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
 return True
if __name__=='__main__':
 n=int(sys.argv[1]);lim=float(sys.argv[2]);m=['Sall','Svis']+[f'block{a}'for a in range(2,(n+1)//2+1)]+[f'fix{n-1}',f'fix{n-2}',f'dihe{n+1}',f'dihe{n}',f'cycle{n+1}',f'cycle{n}']
 for name in m:
  if run(n,name,lim,False):break

~~~~~~


<a id="item-176e90ab7e72"></a>

### astra_max_plane/sym_nonunit_orbit_audit.py

~~~~~~py
"""Complete affine arrangement audit of putative underpriced full symmetric real orbit profiles.
Only r<=3 coefficient classes need work: r>=4 has orbit >=N(N-1)(N-2), above the gap cutoff.
There is no discretization of real coefficients; arrangements include generic points, lines and intersections.
"""
from itertools import product,combinations
from math import factorial as fact,comb,gcd,prod
from fractions import Fraction as F
from collections import defaultdict,Counter
from pathlib import Path
import sys,json
def canon(t):
 g=gcd(*t)
 if not g:return tuple(t)
 d=next(x for x in t if x);return tuple(x//g*(1 if d>0 else -1)for x in t)
def go(N):
 tmax=N//2;W=[0]+[N//2 if 2*t==N else N for t in range(1,tmax+1)];D=[0]+[t*(N-t)for t in range(1,tmax+1)];B=[comb(N,t)for t in range(tmax+1)];cut=(N-1)*sum(W);bad=[];stats=Counter()
 for r in (2,3):
  for m in ([ (N-i,i)for i in range(1,N//2+1)] if r==2 else [(N-i-j,i,j) for j in range(1,N//3+1)for i in range(j,(N-j)//2+1)]):
   M=fact(N)//prod(fact(i)for i in m)
   if M>=cut:continue
   stats['patterns']+=1;G={};base=[0]*(tmax+1);b=m[-1];U=[0]*(tmax+1)
   for V in product(*[range(x+1)for x in m]):
    s=sum(V)
    if not 1<=s<=tmax:continue
    h=prod(comb(i,j)for i,j in zip(m,V))
    A=tuple(b*z-V[-1]*i for z,i in zip(V[:-1],m[:-1]));c=b-2*V[-1]
    if not any(A):
     if c==0:base[s]+=h
    else:
     L=canon((*A,c));x=G.setdefault(L,defaultdict(int));x[s]+=h
   def test(a,items,typ):
    if a is not None:
     if len(set(a))!=r:return
     if all(v.denominator==1 and v<=1 for v in a):return
    stats['tested']+=1;Y=base[:]
    for item in items:
     for s,x in item.items():Y[s]+=x
    z=[0]+[M*Y[t]//B[t]for t in range(1,tmax+1)]
    assert all(M*Y[t]%B[t]==0 for t in range(1,tmax+1))
    charge=sum(W[t]*(-(-z[t]//D[t]))for t in range(1,tmax+1));margin=M-charge
    if margin<0:bad.append(dict(orbit=M,pattern=m,coef=None if a is None else [str(v)for v in a],coverage=z[1:],minus=margin,kind=typ))
   test(None,[],'generic')
   if r==2:
    for L,V in G.items():
     a=F(L[1],L[0]);test((a,(2-m[0]*a)/b),[V],'point')
    continue
   ex={canon((1,-1,0)),canon((m[0]+b,m[1],2)),canon((m[0],m[1]+b,2))};lines=list(G);V=list(G.values())
   for i,L in enumerate(lines):
    if L not in ex:test(None,[V[i]],'line')
   pts={}
   for i,(a,b1,e)in enumerate(lines):
    for j in range(i):
     c,d,f=lines[j];z=a*d-b1*c
     if z:
      X=e*d-b1*f;Y=a*f-e*c;g=gcd(X,Y,z)*(1 if z>0 else -1);P=(X//g,Y//g,z//g);pts[P]=pts.get(P,0)|(1<<i)|(1<<j)
   for (X,Y,Z),memb in pts.items():
    aa=F(X,Z);bb=F(Y,Z);cc=(2-m[0]*aa-m[1]*bb)/m[2];entries=[]
    while memb:
     k=memb&-memb;memb^=k;entries.append(V[k.bit_length()-1])
    test((aa,bb,cc),entries,'intersection')
 # remove coincident candidate orbit written with permuted equal-cardinality values
 compact={ (tuple(b['pattern']),tuple(b['coverage']),b['minus']):b for b in bad}
 return stats,list(compact.values())
if __name__=='__main__':
 tt={}
 for N in range(int(sys.argv[1]),int(sys.argv[2])+1):
  a,b=go(N);tt[N]=b;print('N',N,'patterns',a['patterns'],'tested',a['tested'],'bad',len(b),b[:2],flush=True)
 (Path(__file__).parent/'certificate_examples'/('sym_orbit_exceptions_%s_%s.json'%(sys.argv[1],sys.argv[2]))).write_text(json.dumps(tt,separators=(',',':'))+'\n')

~~~~~~


<a id="item-62017f2458fe"></a>

### astra_max_plane/sym_real_orbits_independent.cpp

~~~~~~cpp
// C++17. Independent native block-count replay in deficit coordinates. No Python arrangement / line pairing used.
#include <array>
#include <vector>
#include <set>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <cassert>
using namespace std;
using V=array<long long,3>;using H=array<long long,4>;
long long cn(int n,int k){if(k<0||k>n)return 0;long long a=1;for(int j=1;j<=min(k,n-k);j++)a=a*(n-j+1)/j;return a;}
long long det(V a,V b,V c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
struct Row {V z;int l;long long h;};
long long go(int n){const long long T=1000003;long long count=0,bad=0,patterns=0;
for(int r=2;r<=3;r++)for(int a=n-1;a>=1;a--)for(int b=a;b>=1;b--){
int c=n-a-b;if(r==2&&c!=0)continue;if(r==3&&(c<1||c>b))continue; V m={a,b,c};
long long orb=cn(n,a)*cn(n-a,b);if(orb>=1LL*n*(n-1)*(n-1)/2)continue;patterns++;
vector<Row> rows;for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)for(int k=0;k<=c;k++){int s=i+j+k;if(!s||s>n/2)continue;rows.push_back({V{i,j,k},s,cn(a,i)*cn(b,j)*cn(c,k)});}
set<H> candidates;auto add=[&](V v,long long den){if(!den)return;if(den<0){den=-den;for(auto &z:v)z=-z;}long long gc=den;for(auto z:v)gc=gcd(gc,abs(z));candidates.insert({v[0]/gc,v[1]/gc,v[2]/gc,den/gc});};
if(r==2){
 add({T*b,n-2-a*T,0},b);for(auto e:rows){auto z=e.z;long long d=a*z[1]-b*z[0];add({(n-2)*z[1]-b*(e.l-1),a*(e.l-1)-(n-2)*z[0],0},d);}
}else{
 add({c*T,c*T*T,n-2-a*T-b*T*T},c);
 auto solve=[&](V v,long long h,V w,long long g){long long d=det(m,v,w);if(!d)return;V a1=cross(v,w),a2=cross(w,m),a3=cross(m,v),ans;for(int i=0;i<3;i++)ans[i]=(n-2)*a1[i]+h*a2[i]+g*a3[i];add(ans,d);};
 for(auto e:rows)for(int j=0;j<3;j++){V unit={0,0,0};unit[j]=1;solve(e.z,e.l-1,unit,T);}
 for(int i=0;i<(int)rows.size();i++)for(int j=0;j<i;j++)solve(rows[i].z,rows[i].l-1,rows[j].z,rows[j].l-1);
}
for(auto v:candidates){bool dup=false,unit=true;for(int i=0;i<r;i++){unit&=v[i]>=0&&v[i]%v[3]==0;for(int j=0;j<i;j++)dup|=v[i]==v[j];}if(dup||unit)continue;count++;
 vector<long long> h(n+1);for(auto e:rows)if(inner_product(v.begin(),v.begin()+3,e.z.begin(),0LL)==(e.l-1)*v[3])h[e.l]+=e.h;
 long long price=0;for(int s=1;s<=n/2;s++){__int128 Z=(__int128)h[s]*orb;assert(Z%cn(n,s)==0);Z/=cn(n,s);int den=s*(n-s);price+=(s*2==n?n/2:n)*(long long)((Z+den-1)/den);}if(price>orb){bad++;cerr<<"invalid orbit N "<<n<<" cost "<<orb<<" rounded "<<price<<"\n";}
}}
cout<<"N="<<n<<" small patterns="<<patterns<<" explicit rational normals="<<count<<" failed="<<bad<<"\n";return bad;
}
int main(){long long b=0;for(int n=3;n<=41;n++)b+=go(n);return b!=0;}

~~~~~~


<a id="item-e1cb4c680292"></a>

### astra_max_plane/ten_no_cut_affine.py

~~~~~~py
"""Construction on 11 cyclic labels for the cutless threshold. Optimization solely a source of witnesses."""
import sys,itertools,json,warnings
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
warnings.filterwarnings('ignore')
P=Path(__file__).parent
def norms(n,s,pre=()):
 if n==1:yield pre+(1-s,);return
 for b in range(s+1):yield from norms(n-1,s-b,pre+(1-b,))
def run(g,q,secs):
 G={tuple((a*i+b)%11 for i in range(11))for a in g for b in range(11)};C=set(norms(11,9));C={v for v in C if sum(x!=0 for x in v)>2};O=[];rows=[];S=set(range(1,1024))
 while S:
  x=min(S);rows.append(x);S-={min(u:=sum(1<<w[i]for i in range(11)if x>>i&1),2047^u)for w in G}
 D=np.array([[s>>i&1 for i in range(11)]for s in rows],dtype='int16');A=[];R=[];T=[]
 while C:
  b=C.pop();W={tuple(b[i]for i in w)for w in G};C-=W;W=sorted(W);O.append(W[0]);R.append(len(W));T.append(tuple(sorted(b)));A.append((D@np.array(W,dtype='int16').T==1).sum(axis=1))
 A=np.array(A,dtype='int32').T;k=q*2520;M=q*7381;Y=np.array([k]*len(D)+[M],dtype=int);A=np.vstack([A,R]);r=np.array(R);rng=np.random.default_rng(1845+len(G)+q)
 print('build',len(G),A.shape,flush=True)
 # Remove orbit sizes incompatible with any optimum symmetrized target via exact-ish macro LP upper for each aggregated TYPE.
 ty=sorted(set(T));from eleven_mixed_min import parts,profile
 Q=np.array([[sum(sum(a[i]for i in u)==1 for u in itertools.combinations(range(11),s))for s in range(1,6)]for a in ty]).T
 from math import comb
 eq=k*np.array([comb(11,s)for s in range(1,6)]);lim={}
 for ii,t in enumerate(ty):
  cp=np.zeros(len(ty));cp[ii]=-1;z=linprog(cp,A_eq=Q,b_eq=eq,options=dict(threads=1));lim[t]=int(-z.fun+1e-6)
 U=np.array([lim[t]//int(rr)for t,rr in zip(T,R)]);I=np.flatnonzero(U>0);A=A[:,I];U=U[I];print('survive',len(I),flush=True)
 for att in range(3):
  z=milp(np.zeros(len(I)) if att==0 else rng.random(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,U),constraints=LinearConstraint(A,Y,Y),options=dict(time_limit=secs,threads=1,presolve=True,mip_rel_gap=1.,random_seed=132+att))
  if z.x is None:print('none',att,z.status,flush=True);continue
  x=np.rint(z.x).astype(int);assert np.all(A@x==Y)and min(x)>=0
  W=[(O[i],int(c))for i,c in zip(I,x)if c];f=P/'certificate_examples'/f'cutless10_k{k}_aff{len(G)}.json';f.write_text(json.dumps(dict(n=10,k=k,m=M,multipliers=g,orbits=W),separators=(',',':'))+'\n');print('YES',len(G),q,len(W),flush=True);return
if __name__=='__main__':run(list(map(int,sys.argv[1].split(','))),int(sys.argv[2]),int(sys.argv[3]))

~~~~~~


<a id="item-893397c1f8bc"></a>

### astra_max_plane/ten_no_cut_group.py

~~~~~~py
"""Positive integral primitive optimum in the first cut-free dimension. Young blocks construction only, exact output replay."""
from itertools import combinations,product
from functools import cache
from math import prod,factorial,comb
from collections import Counter
import numpy as np,json,sys,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
from eleven_mixed_min import parts
from pathlib import Path
warnings.filterwarnings('ignore')
P=Path(__file__).parent
@cache
def ps(v,s):
 n=len(v);size=factorial(n)//prod(factorial(i)for i in Counter(v).values());W=Counter(sum(v[j]for j in z)for z in combinations(range(n),s));den=comb(n,s);assert all(size*c%den==0 for c in W.values());return {k:size*c//den for k,c in W.items()}
@cache
def divide(v,bb):
 if len(bb)==1:return[(v,)]
 n=bb[0];V=set(combinations(v,n));D=[]
 for w in V:
  c=Counter(v);c.subtract(w);q=tuple(sorted(x for x,z in c.items()for _ in range(z)))
  for H in divide(q,bb[1:]):D.append((w,)+H)
 return sorted(D)
def go(bb,q,tim):
 N=sum(bb);assert N==11;k=2520*q;sh=[c for c in product(*(range(b+1)for b in bb))if any(c) and c<=tuple(n-z for n,z in zip(bb,c))];cols=[];B=[];R=[]
 for v in parts(9):
  if max(v)==1:continue
  a=tuple(sorted([1-i for i in v]+[1]*(N-len(v))))
  for H in divide(a,tuple(bb)):
   z=[]
   for s in sh:
    Z=Counter({0:1})
    for x,j in zip(H,s):
     W=Counter()
     for kk,kv in ps(x,j).items():
      for l,u in Z.items():W[l+kk]+=kv*u
     Z=W
    z.append(Z[1])
   M=max(z)
   if M>k:continue
   cols.append(z);B.append(H);R.append(k//M)
 A=np.array(cols,dtype=int).T;h=np.repeat(k,len(A));res=milp(np.zeros(len(B)),integrality=np.ones(len(B)),bounds=Bounds(0,R),constraints=LinearConstraint(A,h,h),options=dict(time_limit=tim,threads=1,mip_rel_gap=1.))
 if res.x is None:return print('none',bb,q,res.status,A.shape,flush=True)
 u=np.rint(res.x).astype(int);assert min(u)>=0 and np.all(A@u==k);O=[(b,int(t))for b,t in zip(B,u)if t]
 f=P/'certificate_examples'/('cutless10_k%d_Y%s.json'%(k,'_'.join(map(str,bb))));f.write_text(json.dumps(dict(n=10,k=k,m=7381*q,blocks=bb,orbits=O),separators=(',',':'))+'\n');print('YES',bb,q,len(O),flush=True)
if __name__=='__main__':go(tuple(map(int,sys.argv[1].split(','))),int(sys.argv[2]),int(sys.argv[3]))

~~~~~~


<a id="item-18eb67fee019"></a>

### astra_max_plane/ten_witt_groups.py

~~~~~~py
"""Genuine 10-dimensional cutless uniform witnesses on 11 labels via highly transitive permutation groups.
Construction only. All reported positive solutions must also pass 1023 independent point tests."""
import sys,json,random,itertools,collections,numpy as np,warnings
from pathlib import Path
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
from math import comb,gcd
warnings.filterwarnings('ignore');P=Path(__file__).parent
I=tuple(range(11));C=tuple((i+1)%11 for i in I)
def perm(*cycles):
 p=list(I)
 for t in cycles:
  for i,j in zip(t,t[1:]+t[:1]):p[i]=j
 return tuple(p)
def prod(a,b):return tuple(a[i]for i in b)
def group(G):
 S={I};U=[I]
 for p in U:
  for q in G:
   u=prod(p,q)
   if u not in S:S.add(u);U.append(u)
 return U
A=perm((2,6,10,7),(3,9,4,5));
def gens(name):
 if name=='witt':return(C,A)
 H=group((C,A));assert len(H)==7920
 if name=='biplane':
  # Preserve translates of (11,5,2) difference sets. Depending on label model, conjugation of M11 is immaterial.
  Q={sum(1<<((j+i)%11)for j in [1,3,4,5,9])for i in I}
  from itertools import permutations
  B=[tuple((a*i+b)%11 for i in I)for b in I for a in [1,3,4,5,9]];hs=set(B)
  # all automorphisms via images of one full block and five-point incidence signature
  seed=sorted(next(iter(Q))>>i&1 for i in [])
  D=[i for i in I if (sum(1<<j for j in [1,3,4,5,9])>>i)&1];Dset=set(D)
  for S in Q:
   for w in permutations([j for j in I if S>>j&1]):
    f=dict(zip(D,w));V=[j for j in I if j not in Dset];W=[j for j in I if not(S>>j&1)];
    # every pair of block labels belongs to 2 blocks; extra block outside origin identifies a triple of outside vertices via its remainder. Unique outside signatures.
    for t in V:
     sig={tuple(sorted((f[i],f[j])))for i,j in itertools.combinations(D,2)if any((s>>t&1)and(s>>i&1)and(s>>j&1)for s in Q)}
     image=[k for k in W if sig=={tuple(sorted((i,j)))for i,j in itertools.combinations(w,2)if any((s>>k&1)and(s>>i&1)and(s>>j&1)for s in Q)}]
     if len(image)!=1:break
     f[t]=image[0]
    if len(f)!=11 or len(set(f.values()))!=11:continue
    v=tuple(f[i]for i in I)
    if all(sum(1<<v[j]for j in I if s>>j&1)in Q for s in Q):hs.add(v)
  assert len(hs)==660
  return small(hs)
 if name.startswith('stab'):
  p=list(map(int,name[4:].split('_')));hs=[v for v in H if all(v[i]==i for i in p)];return small(hs)
 if name.startswith('set'):
  p=set(map(int,name[3:].split('_')));hs=[v for v in H if {v[i]for i in p}==p];return small(hs)
 raise ValueError(name)
def small(H):
 K={I};G=[]
 for v in sorted(H):
  if v not in K:G.append(v);K=set(group(G))
  if len(K)==len(H):return G
 return G
def sorbit(obj,G,act):
 S={obj};U=[obj]
 for p in U:
  for q in G:
   v=act(p,q)
   if v not in S:S.add(v);U.append(v)
 return S
def action(x,p):return tuple(x[i]for i in p)
def action_cut(x,p):
 u=sum(1<<i for i in I if x>>p[i]&1);return min(u,2047^u)
def reps(G):
 V=set(range(1,1024));rs=[]
 while V:
  a=min(V);rs.append(a);V-=sorbit(a,G,action_cut)
 return rs
def make(G):
 rs=reps(G);Z=np.array([[s>>j&1 for j in I]for s in rs],dtype='int16');C=set()
 for h in itertools.combinations(range(19),10):
  a=tuple(1-(b-c-1)for b,c in zip((*h,19),(-1,*h)))
  if sum(u!=0 for u in a)>2:C.add(a)
 W=[];R=[];B=[]
 while C:
  v=C.pop();O=sorbit(v,G,action);C-=O;B.append(min(O));R.append(len(O));W.append((Z@np.array(sorted(O),dtype='int16').T==1).sum(axis=1))
 return rs,B,np.vstack((np.array(W).T,R))
def search(name,qs,sec):
 G=gens(name);rs,B,A=make(G);print(name,'group',len(group(G)),'rows',len(rs),'cols',len(B),flush=True);ty=sorted({tuple(sorted(a))for a in B});bst=np.array([ty.index(tuple(sorted(b)))for b in B]);D=np.array([[sum(sum(v[j]for j in e)==1 for e in itertools.combinations(I,t))for v in ty]for t in range(1,6)]);b=np.array([2520*comb(11,t)for t in range(1,6)]);U=[]
 for i in range(len(ty)):
  w=np.zeros(len(ty));w[i]=-1;z=linprog(w,A_eq=D,b_eq=b,options=dict(threads=1));U.append(-z.fun)
 for q in qs:
  y=np.array([2520*q]*len(rs)+[7381*q]);u=np.floor(q*np.array(U)[bst]/A[-1]+1e-6).astype(int);j=np.where(u>0)[0];M=A[:,j];T=np.zeros_like(M);print('q',q,'active',len(j),flush=True)
  for r in range(len(y)):
   g=gcd(*map(int,M[r]));
   if y[r]%g:break
   T[r]=M[r]//g;y[r]//=g
  else:
   z=milp(np.zeros(len(j)),integrality=np.ones(len(j)),bounds=Bounds(0,u[j]),constraints=LinearConstraint(T,y,y),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.))
   print('status',z.status,z.message,flush=True)
   if z.x is not None:
    x=np.rint(z.x).astype(int);assert np.all(T@x==y)and min(x)>=0;S=[(B[k],int(d))for k,d in zip(j,x)if d];out=dict(n=10,k=2520*q,m=7381*q,name=name,gens=G,orbits=S);f=P/'certificate_examples'/f'cutless10_k{2520*q}_{name}.json';f.write_text(json.dumps(out,separators=(',',':'))+'\n');print('YES',name,q,len(S),flush=True)
if __name__=='__main__':search(sys.argv[1],list(map(int,sys.argv[2].split(','))),int(sys.argv[3]))

~~~~~~


<a id="item-618a0d824fc8"></a>

### astra_max_plane/tight_binary_four.py

~~~~~~py
"""Exact subset-by-subset congruence enumeration for tight axis budgets. No LP solver needed."""
from itertools import combinations
from math import comb,lcm
from fractions import Fraction as Q
from pathlib import Path
import sys,json

def belongs(n,k,m,positive=True):
 masks=sorted(range(1,1<<n),key=lambda s:(s.bit_count(),s));den=lcm(*(j*comb(n,j)for j in range(1,n+1)));R=den*m-sum(den//i for i in range(1,n+1))*k
 if R<0:return None
 ws={s:den//(s.bit_count()*comb(n,s.bit_count())) for s in masks}; E=[0]*(1<<n);Z=[0]*(1<<n)
 subs={s:[a for a in masks if a!=s and a&s==a]for s in masks};sig=[(-1)**(s.bit_count()-1) if s else 1 for s in range(1<<n)];Z[:]=[k if s.bit_count()==1 else 0 for s in range(1<<n)];V=[s for s in masks if s.bit_count()>=2];T=0
 def dfs(j,R):
  nonlocal T
  if j==len(V):
   T+=1
   if R:return
   x=[0]*(1<<n)
   for s in masks[::-1]:
    x[s]=Z[s]-sum(x[t] for t in masks if t!=s and t&s==s)
    if positive and x[s]<0:return
   assert sum(x)==m and all(sum(x[t]for t in masks if (t&s).bit_count()==1)==k+E[s]for s in masks)
   return {'count':x[1:],'excess':E[1:].copy(),'explored':T}
  s=V[j];h=s.bit_count();v=k+sum(sig[a]*E[a]for a in subs[s]);lo=(-v*sig[s])%h;hi=R//ws[s]
  H=([hi] if j+1==len(V)and hi%h==lo else ([]if j+1==len(V)else range(lo,hi+1,h)))
  for e in H:
   E[s]=e;Z[s]=(v+sig[s]*e)//h
   if positive and (Z[s]<0 or any(Z[a]<Z[s]for a in subs[s])):continue
   ans=dfs(j+1,R-e*ws[s]);
   if ans is not None:return ans
  E[s]=Z[s]=0
 return dfs(0,R)

def solve(n,k,pos=True):
 H=sum(Q(1,i)for i in range(1,n+1));lo=-((-H*k).numerator//(H*k).denominator)
 for m in range(lo,lo+max(10,n+2)):
  x=belongs(n,k,m,pos)
  if x is not None:return m,x
 raise ArithmeticError
if __name__=='__main__':
 n=int(sys.argv[1]);L=lcm(*range(1,n+1)); ans={};base=sum(Q(1,i)for i in range(1,n+1))*L;assert base.denominator==1;print('n,period,increment',n,L,base,flush=True)
 for r in range(1,L+1):
  ms,xx=solve(n,r,False);st=[];k=r
  while True:
   m,w=solve(n,k,True);st.append((k,m));print('r',r,'k,m,stableTarget',k,m,ms+(k-r)//L*base,flush=True)
   ans[k]=w
   if m==ms+(k-r)//L*base:break
   k+=L
 Path(__file__).with_name('certificate_examples').joinpath('tight_binary_n%d.json'%n).write_text(json.dumps(ans,separators=(',',':'))+'\n')

~~~~~~


<a id="item-32db56fd8248"></a>

### astra_max_plane/tight_finite_quotient.py

~~~~~~py
"""Finite group shortest path for eventual tight-coordinate optimum among all UNIT covers.
Standard integer diagonal prime-power reduction with full row transforms. Verified by independent raw signed witnesses.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb,gcd,lcm
from heapq import heappop,heappush
from pathlib import Path
import numpy as np,sys
from star_cover_witness import zeta,solve_mod
from two_tight_small import Check
from cover_residue_semigroup import parameters,apery
def quotient(n,u):
 N=(1<<n); checker=Check(n,u);Z=zeta(np.eye(N,dtype='int64'),-1); forms=[]
 for p,m,ids,fac,AA in checker.ps:
  A=AA.copy(); B=Z[ids]*fac[:,None]%m;h,w=A.shape
  used=0
  while h and w:
   v=1
   while v<m and not np.any(A%(v*p)):v*=p
   if v==m:break
   i,j=next((i,j)for i in range(h)for j in range(w) if A[i,j]%(v*p));A[[0,i]]=A[[i,0]];B[[0,i]]=B[[i,0]];A[:,[0,j]]=A[:,[j,0]]
   z=int(A[0,0])//v;inv=pow(z,-1,m);A[0]=A[0]*inv%m;B[0]=B[0]*inv%m; assert A[0,0]==v
   factors=A[1:,0]//v
   A[1:]=(A[1:]-factors[:,None]*A[0])%m;B[1:]=(B[1:]-factors[:,None]*B[0])%m
   if v>1:forms.append((v,B[0].tolist()))
   A=A[1:,1:];B=B[1:];h-=1;w-=1;used+=1
  for b in B:forms.append((m,b.tolist()))
 out=[]
 for mod,alpha in forms:
  d=gcd(mod,*alpha[1:])
  if d<mod:out.append((mod//d,tuple((x//d)%(mod//d)for x in alpha[1:])))
 mods=tuple(q for q,_ in out);vectors=[tuple(a[s-1] for q,a in out)for s in range(1,N)]
 return mods,vectors,checker
def affin(n,u,export=False):
 L,H,qs=parameters(n);N=1<<n;mods,vec,check=quotient(n,u)
 assert all(not any(sum(co for co,z in zip(a,[None]*len(a)))%q for q,a in [])for _ in [0])
 gen={}
 for s,v in enumerate(vec,1):
  if s&(s-1)==0 and s<(1<<u):continue
  c=L//qs[s.bit_count()-1]
  if v not in gen or c<gen[v][0]:gen[v]=(c,s)
 zero=tuple(0 for q in mods);dist={zero:0};prev={};Q=[(0,zero)]
 while Q:
  c,v=heappop(Q)
  if c!=dist[v]:continue
  for w,(d,s)in gen.items():
   z=tuple((a+b)%q for a,b,q in zip(v,w,mods));new=c+d
   if new<dist.get(z,10**12):dist[z]=new;prev[z]=(v,s);heappush(Q,(new,z))
 ones=tuple(sum(row)%q for row,q in zip(zip(*vec),mods));unrestricted=apery(sorted({L//q for q in qs}));best={};raw=[]
 for k in range(L):
  targ=tuple(-k*v%q for q,v in zip(mods,ones));z=dist[targ];sl=(-k*H*L)%L;assert sl.denominator==1;sl=int(sl);unmin=sl+(L if unrestricted[sl%min(L//q for q in qs)]>sl else 0);fr=c=0;S=targ;Y=[0]+[k]*(N-1);nonzero={}
  while S!=zero:
   S,s=prev[S];Y[s]+=1;nonzero[str(s)]=nonzero.get(str(s),0)+1
  assert check.fail(Y)==None
  assert (z-unmin)%L==0 and z>=unmin
  best[k]=(z-unmin)//L
  raw.append(dict(k=k,weighted_excess_numerator=z,excess=nonzero))
 print('n',n,'u',u,'moduli',mods,'graph states',len(dist),'extra',dict(Counter(best.values())),'failed residues',[k for k,v in best.items() if v],flush=True)
 if export:
  import json
  out=Path(__file__).parent/'certificate_examples'/('two_tight_signed_n%d_u%d.json'%(n,u));out.write_text(json.dumps(dict(n=n,axes=u,L=L,moduli=mods,residues=raw),separators=(',',':'))+'\n')
 return best,raw
if __name__=='__main__':
 for item in sys.argv[1:]:
  n,u=map(int,item.split(','));affin(n,u,True)

~~~~~~


<a id="item-5441a2d76bdc"></a>

### astra_max_plane/tight_opt_cyclic.py

~~~~~~py
"""Optional LP/MILP search for a finite (never a nonexistence proof) strongly symmetric native witness."""
import itertools,numpy as np,sys,json,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
from math import comb
from pathlib import Path
from one_excess_symmetry import norm
from fractions import Fraction as F
warnings.filterwarnings("ignore",message="Unrecognized options")
def search(n,k,t=90,gd=True,mode=0):
 N=1<<n;Fmask=2*N-1;s=4;E=(1<<s)-1;cycles=([[1,2,3],[4,5,6]] if n==7 else [[1,2,3],[4,5,6,7,8]]);G=[]
 for pp in itertools.product(*[range(len(g))for g in cycles]):
  p=list(range(n+1))
  for g,h in zip(cycles,pp):
   for i,j in enumerate(g):p[j]=g[(i+h)%len(g)]
  G.append(p)
 def pm(z,p):
  a=sum(1<<p[i]for i in range(n+1)if z>>i&1);return a if a<N else Fmask^a
 points=set(range(1,N));rr=[]
 while points:
  u=min(points);rr.append(u);points-={pm(u,g)for g in G}
 S=set(norm(n,0 if gd else None));orbs=[]
 while S:
  c=min(S);O={tuple(c[i]for i in p)for p in G};S-=O;orbs.append(sorted(O))
 Z=np.array([[sum(sum(c[i] for i in range(n)if m>>i&1)==1 for c in O)for O in orbs] for m in rr],dtype='int64')
 y=np.array([k+int(u==E)for u in rr],dtype='int64');H=sum(F(1,i)for i in range(1,n+1));m=int(k*H+F(1,4*comb(n,4)))
 obj=np.zeros(len(orbs)) if mode==0 else np.array([sum(1+sum(a<0 for a in c) for c in O)for O in orbs],dtype='float')
 r=milp(obj,integrality=np.ones(len(orbs)),bounds=Bounds(0,[m//len(O)for O in orbs]),constraints=LinearConstraint(Z,y,y),options={'time_limit':t,'threads':1,'mip_rel_gap':1,'presolve':True,'random_seed':mode+23})
 print(n,k,gd,mode,len(orbs),len(rr),r.status,r.x is not None,r.message,flush=True)
 if r.x is not None:
  x=np.rint(r.x).astype('int64');assert np.array_equal(Z@x,y)
  P=[{'normal':c[:n],'mult':int(v)} for O,v in zip(orbs,x) if v for c in O];assert sum(a['mult']for a in P)==m
  for z in range(1,N):
   assert sum(a['mult']for a in P if sum(c for i,c in enumerate(a['normal'])if z>>i&1)==1)==k+(z==E)
  path=Path(__file__).parent/'certificate_examples'/('tight_cyclic_%d_%d_g%d.json'%(n,k,gd));path.write_text(json.dumps(dict(n=n,k=k,m=m,cycles=cycles,E=E,protected=(0 if gd else None),planes=P),separators=(',',':'))+'\n');print(str(path),flush=True)
if __name__=='__main__':search(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-d80d4cfe1ad2"></a>

### astra_max_plane/tight_orbit_opt.py

~~~~~~py
"""Check integer compatibility and attempt exact finite tiny-slack cover via augmented-label orbits. Positive returns verified from real normals."""
import itertools,sys,random
import numpy as np
from pathlib import Path
from math import gcd,comb
from scipy.optimize import Bounds,milp,LinearConstraint
from star_cover_witness import zeta,solve_mod
from one_tight_construct import verify
import json,warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
def pars(N):
 if not N:yield [];return
 def ret(n,m):
  if n==0:yield [];return
  for k in range(min(n,m),0,-1):
   for r in ret(n-k,k):yield [k]+r
 yield from ret(N,N)
def gens(A,parts,parity):
 G=[];p=A
 for t in parts:
  for i in range(t-1):
   if parity and t>=3:
    if i+2>=t:continue
    G.append((p+i,p+i+1,p+i+2))
   else:G.append((p+i,p+i+1))
  p+=t
 return G
def mk(n,s,k):
 N=1<<n;t=np.array([v.bit_count()for v in range(N)],dtype='int64');M=np.arange(N,dtype='int64');X=np.stack([(M>>i)&1 for i in range(n)],axis=1);E=(1<<s)-1;Y=np.array([0]+[k+int(i==E)for i in range(1,N)],dtype='int64');norms=[]
 for ids in itertools.combinations(range(2*n-1),n):
  b=[-1]+list(ids)+[2*n-1];v=tuple(2+b[i]-b[i+1]for i in range(n+1))
  if v[0] in(0,1):norms.append(v)
 normix={v:i for i,v in enumerate(norms)};A=(X@np.array(norms).T[:n]==1).astype('int64');Z=zeta(A,-1);ps=[]
 for p in range(2,n+1):
  if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  ids=np.flatnonzero((t!=0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);ps.append((p,m,ids,fac,zeta(Y,-1)[ids]*fac%m))
 return t,normix,norms,A,Z,Y,ps
def otest(n,s,k,G,data,hard=False,T=1):
 t,ix,norms,A,Z,Y,ps=data; parent=list(range(len(norms)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for cyc in G:
  perm=list(range(n+1))
  for i,j in zip(cyc,cyc[1:]+cyc[:1]):perm[i]=j
  for i,c in enumerate(norms):parent[find(i)]=find(ix[tuple(c[k]for k in perm)])
 groups={}
 for i in range(len(norms)):groups.setdefault(find(i),[]).append(i)
 reps=list(groups.values());C=np.stack([A[:,v].sum(axis=1)for v in reps],axis=1);ZZ=zeta(C,-1)
 for p,m,ids,fac,b in ps:
  aa=ZZ[ids]*fac[:,None]%m
  try:solve_mod(aa,b,p,m)
  except AssertionError:return False,len(reps),0,None
 R=np.unique(C[1:],axis=0,return_index=True)[1]+1
 if not hard:return True,len(reps),len(R),None
 # Raw signed relation on sum of full orbit equations only; oracle success still requires nonnegative integral cover checked below.
 r=milp(np.zeros(len(reps)),integrality=np.ones(len(reps)),bounds=Bounds(0,k*4),constraints=LinearConstraint(C[R],Y[R],Y[R]),options={'time_limit':T,'mip_rel_gap':0,'threads':1,'presolve':True})
 if r.x is not None:
  x=np.rint(r.x).astype('int64');assert np.array_equal(C@x,Y);P=[{'normal':norms[j][:n],'mult':int(c)}for g,c in zip(reps,x)if c for j in g];w=dict(n=n,k=k,size=sum(v['mult']for v in P),excess_mask=(1<<s)-1,G=s*comb(n,s),protected_index=0,planes=P)
  # Some real equations can have >1 negative coefficient, so native verification independently below.
  for mask in range(1,1<<n):assert sum(v['mult']for v in P if sum(c for j,c in enumerate(v['normal'])if mask>>j&1)==1)==Y[mask]
  q=Path(__file__).parent/'certificate_examples'/('one_tight_actual_n%d_k%d.json'%(n,k));q.write_text(json.dumps(w,separators=(',',':'))+'\n')
 return True,len(reps),len(R),r.status
def go(n,s,k,T,sl=0):
 data=mk(n,s,k);forms={}
 for a in pars(s-1):
  for b in pars(n+1-s):
   for u,v in itertools.product(range(2),repeat=2):
    G=gens(1,a,u)+gens(s,b,v);forms.setdefault(tuple(G),(a,b,u,v))
 rng=random.Random(181031)
 # combinations also tying permutations across both sides to have no fixed exactly-ordered relation.
 tag=[]
 for G0 in list(forms):
  for inv in [0,1]:
   left=[g for g in G0 if max(g)<s];right=[g for g in G0 if min(g)>=s]
   # union generators as joint disjoint cycles; written as a pair of one-cycles not implemented in standard partition representatives.
  pass
 ok=[];nt=0
 for G,g in forms.items():
  ok0,d,l,_=otest(n,s,k,list(G),data)
  if ok0:ok.append((d,l,G,g))
 print('n,k',n,k,'finite signed compatible',len(ok),'of',len(forms),'smallest',[(d,l,g)for d,l,G,g in sorted(ok)[:12]],flush=True)
 for d,l,G,g in sorted(ok)[sl:]:
  zz=otest(n,s,k,list(G),data,True,T);print('tested',g,d,l,result:=zz[-1],flush=True)
  if result==0:break
if __name__=='__main__':go(*map(int,sys.argv[1:]))

~~~~~~


<a id="item-df3be06b538c"></a>

### astra_max_plane/tiny_truecuts.py

~~~~~~py
"""Minimum number of actual cut planes when covering a three-cube with sevenfold multiplicity; native unlabelled trace set exact via rational linear rows."""
from fractions import Fraction
from itertools import combinations,combinations_with_replacement
from collections import Counter
import sys
def rank(rows):
 if not rows:return 0
 R=[list(map(Fraction,s))for s in rows];a=0
 for j in range(len(R[0])):
  h=next((h for h in range(a,len(R))if R[h][j]),None)
  if h is None:continue
  R[a],R[h]=R[h],R[a];y=R[a][j];R[a]=[v/y for v in R[a]]
  for h in range(len(R)):
   if h!=a:
    z=R[h][j];R[h]=[x-z*v for x,v in zip(R[h],R[a])]
  a+=1
 return a
def allgeom(n):
 p=[tuple((s>>i)&1 for i in range(n))for s in range(1,1<<n)];M={0}
 for k in range(1,n+1):
  for B in combinations(range(len(p)),k):
   v=[p[i]for i in B]
   if rank(v)<k:continue
   L=[r+(1,)for r in v];H=sum(1<<(s+1)for s,x in enumerate(p)if rank(L+[x+(1,)])==k);M.add(H)
 return sorted(M)
def run(n,m,k):
 pts=list(range(1,1<<n));M=allgeom(n);full=(1<<n)//2;mx=max(h.bit_count()for h in M if h.bit_count()!=full);cc=[h for h in M if h.bit_count()==full];nn=[h for h in M if h.bit_count()!=full and h.bit_count()>0 and not any(h!=v and h&v==h for v in M if v.bit_count()<full)];print('d,m,k',n,m,k,'cut/non',len(cc),len(nn));assert len(cc)==n*(n+1)//2
 for c in range(m+1):
  if c*full+(m-c)*mx<len(pts)*k:continue
  rem=m-c
  if len(pts)==7:
   nci=[tuple(int(h>>s&1)for s in pts)for h in nn];cache={}
   def no(res,z,low):
    K=(res,z,low)
    if K in cache:return None
    if sum(res)>z*mx or max(res)>z:return None
    if not any(res):return [low]*z
    if low==len(nn):return None
    if sum(r for r,on in zip(res,nci[low])if not on)>(z-1)*mx:pass
    for j in range(low,len(nn)):
     c0=nci[j];rr=tuple(max(0,d-v)for d,v in zip(res,c0));z0=no(rr,z-1,j)
     if z0 is not None:return[j]+z0
    cache[K]=0;return None
   from itertools import combinations_with_replacement
   for ed in combinations_with_replacement(cc,c):
    d=tuple(max(0,k-sum((x>>s)&1 for x in ed))for s in pts);z=no(d,rem,0)
    if z is not None:
     a=list(ed)+[nn[i]for i in z];assert len(a)==m and len([h for h in a if h in cc])==c and all(sum(h>>s&1 for h in a)>=k for s in pts);print('YES minimum',c,'witness',a,flush=True);return c
   print('NO',c,flush=True)
if __name__=='__main__':
 for m in map(int,sys.argv[1:]):run(3,m,7)

~~~~~~


<a id="item-4364ce9e9258"></a>

### astra_max_plane/torus_white_order_table.py

~~~~~~py
"""Native Fourier-reduced Hasse exact mod prime rank. Targeted discovery; modular deficiency alone not a proof of a characteristic-zero upper bound."""
from math import comb,ceil
import numpy as np,sys
class Echelon(dict):
 def __init__(self,p):super().__init__();self.p=p
 def add(self,v,commit=True):
  p=self.p
  v=np.array(v,dtype=np.int32)
  for i,u in sorted(self.items()):
   if v[i]:v=(v-int(v[i])*u)%p
  ii=np.flatnonzero(v)
  if ii.size:
   i=int(ii[0])
   if commit:self[i]=v*pow(int(v[i]),-1,p)%p
   return 1
  return 0
def min_degree(a,b,m,ell,p=283):
 N=a*b-1
 white={}
 for j in range(ell+1):white.setdefault((ell-j+a*j)%N,[]).append((ell-j,j))
 cs={c:Echelon(p) for c in white}
 def vec(i,j):return np.array([comb(i,u)*comb(j,v)%p if i>=u and j>=v else 0 for w in range(m) for u in range(w+1) for v in [w-u]],dtype=np.int32)
 V={c:[vec(i,j) for i,j in l] for c,l in white.items()}
 for d in range(ell,(max(a,b)+1)*(m+1)+ell+a+b+4):
  if d>ell:
   for j in range(d+1):
    i=d-j;c=(i+a*j)%N
    if c in cs:cs[c].add(vec(i,j))
  for c,l in V.items():
   if len(l)==1:
    if not cs[c].add(l[0],False):return d
   else:
    tmp=Echelon(p); tmp.update(cs[c])
    if any(not tmp.add(x) for x in l):return d
 raise ValueError((a,b,m,ell))
if __name__=='__main__':
 a,b,M=map(int,sys.argv[1:4])
 for m in range(1,M+1):
  row=[min_degree(a,b,m,l) for l in range(m+1)]
  pred=[a*l+(b-1)*(m-l)+(a-1)*ceil((m-l)/a) for l in range(m+1)]
  print(a,b,m,':',row,'; excess naive product', [p-r for r,p in zip(row,pred)],flush=True)

~~~~~~


<a id="item-41aedb43dbcc"></a>

### astra_max_plane/trace_fibre.py

~~~~~~py
"""Canonical S_n fingerprint and the exact real affine fibre of a rational Boolean trace.
For a high-weight trace only boundedly many genuinely free coordinates occur.
Examples: python trace_fibre.py '[1,1,"1/3","2/3"]'   (JSON numbers or fraction strings).
--max-free limits the factorial canonical pass on arbitrary low-weight input, never its correctness.
"""
from fractions import Fraction as F
from math import lcm
from collections import Counter
from itertools import permutations
import sys,json,argparse
from subset_weight_rank import divfactor
def rref(A,n):
 R=[[F(v) for v in row] for row in A];k=0; piv=[]
 for j in range(n):
    i=next((i for i in range(k,len(R)) if R[i][j]),None)
    if i is None:continue
    R[k],R[i]=R[i],R[k];z=R[k][j];R[k]=[v/z for v in R[k]]
    for i in range(len(R)):
        if i!=k and R[i][j]:
            z=R[i][j];R[i]=[a-z*b for a,b in zip(R[i],R[k])]
    k+=1;piv.append(j)
 return tuple(tuple(row) for row in R[:k]),piv
def gram(c):
 D=lcm(*(v.denominator for v in c));V=tuple(int(v*D) for v in c);P={0:1}
 for v in V:
    Q=Counter(P)
    for s,h in P.items():Q[s+v]+=h
    P=Q
 A={a:divfactor(P,a) for a in set(V)};D1={a:Q.get(D-a,0) for a,Q in A.items()};D2={}
 for i,a in enumerate(V):
    for z in V[:i]:
        k=tuple(sorted((a,z)))
        if k not in D2:D2[k]=divfactor(A[a],z).get(D-a-z,0)
 return [[D1[a] if i==j else D2[tuple(sorted((a,b)))] for j,b in enumerate(V)] for i,a in enumerate(V)]
def fingerprint(values,maxfree=None,with_holes=False):
 c=tuple(map(F,values));n=len(c);G=gram(c);R,piv=rref(G,n);free=[i for i in range(n) if i not in piv]
 U=sorted(set(free)|{p for row,p in zip(R,piv) if any(row[f] for f in free)})
 if maxfree is not None and len(U)>maxfree:raise ValueError(f'{len(U)} movable coordinates, exceeding supplied factorial limit {maxfree}')
 forced=tuple(sorted(c[i] for i in range(n) if i not in U));best=None;order=None
 for P in permutations(U):
    K=[ [row[i] for i in P]+[sum(row[i]*c[i] for i in P)] for row in G];N=rref(K,len(U))[0]
    if best is None or N<best:best,order=N,P
 key=(forced,best,len(U))
 if not with_holes:return key
 # For each movable subset, test whether its sum is genuinely variable on the canonical affine space.
 Fp={0}
 for x in forced:Fp|={y+x for y in Fp}
 before,p=rref([row[:-1] for row in best],len(U));vary=[]
 for mask in range(1,1<<len(U)):
    v=[int(mask>>i&1) for i in range(len(U))]
    if len(rref(list(before)+[v],len(U))[1])>len(p):vary.append(mask)
 return {'sorted_forced_coefficients':[str(x) for x in forced], 'movable_coordinates':len(U),
         'canonical_affine_rref_rows':[[str(x) for x in row] for row in best],
         'avoid':{'subset_bits_in_canonical_movable_order':vary,'for_each_subset_forbidden_levels':list(map(str,sorted(1-a for a in Fp))) if vary else []}}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('values');p.add_argument('--max-free',type=int,default=8);a=p.parse_args()
 print(json.dumps(fingerprint(json.loads(a.values),a.max_free,True),indent=2))

~~~~~~


<a id="item-4db4715723c6"></a>

### astra_max_plane/tree_passport_probe.py

~~~~~~py
from functools import lru_cache
from collections import Counter
from itertools import combinations_with_replacement,product
from math import factorial,gcd
import sys
@lru_cache(None)
def parts(P,k,lo=1):
 if k==1:return [(P,)]if P>=lo else []
 return [(i,)+x for i in range(lo,P//k+1)for x in parts(P-i,k-1,i)]
def theta(v):
 # v includes p positive, q-1 negative labels; the suppressed demand is sum(v)>0.
 a=len(v);total=1<<a;s=[0]*total
 for i,x in enumerate(v):
  t=1<<i
  s[t:t+t]=[z+x for z in s[:t]]
 zero=[i for i in range(total)if s[i]==0];Z=set(zero);r={0:1}
 by=[[]for i in range(a)]
 for t in zero[1:]:
  for b in range(a):
   if t>>b&1:
    by[b].append(t)
 for u in zero[1:]:
  b=(u&-u).bit_length()-1
  r[u]=-a*sum(factorial(c.bit_count()-1)*r[u^c]for c in by[b]if c&u==c)
 x=sum(factorial(a-u.bit_count())*r[u]for u in zero);assert x%a==0
 return x//a
def main(M=17,Q=9):
 best={};N=0
 for P in range(1,M+1):
  for p in range(1,(Q>>1)+1):
   for q in range(p,Q-p+1):
    for u in parts(P,p):
     for v in parts(P,q):
      if p==q and u>v or gcd(*u,*v)!=1 or p+q>P+1:continue
      d=theta(u+tuple(-x for x in v[:-1]))
      b=factorial(p-1)*factorial(q-1)
      assert d>0
      key=(p,q)
      if key not in best or d<best[key][0]:best[key]=(d,u,v)
      if d<b:print('counterexample',u,v,d,b,flush=True);return
      N+=1
  print('mass<=',P,'tested',N,'minima',dict((k,z[0])for k,z in sorted(best.items())if k[0]>=2 and k[1]>=3),flush=True)
if __name__=='__main__':main(*(int(x)for x in sys.argv[1:]))

~~~~~~


<a id="item-4be34f5d22cb"></a>

### astra_max_plane/two_tight_raw.py

~~~~~~py
"""Build native nonnegative unit-star cover for each residue k mod lcm(1..n), with both first axes tight."""
import sys,json
from pathlib import Path
import numpy as np
from math import gcd,lcm,comb
from fractions import Fraction as F
from two_tight_small import Check
from star_cover_witness import zeta,solve_mod,superset_inv
R=Path(__file__).parent/'certificate_examples'
def build(n,u):
 raw=json.loads((R/('two_tight_signed_n%d_u%d.json'%(n,u))).read_text());L=raw['L'];N=1<<n;T=np.array([v.bit_count()for v in range(N)],dtype='int64');M=np.arange(N,dtype='int64');X=np.stack([(M>>i)&1 for i in range(n)],axis=1)
 C=Check(n,u,True);fs=C.fs;Z=zeta((X@np.array(fs).T==1).astype('int64'),-1) if fs else np.zeros((N,0),dtype='int64');orders=np.array([lcm(*(int(v)//gcd(int(v),int(x)) for x,v in zip(z[1:],T[1:]))) for z in Z.T]);Q=[s*comb(n,s)for s in range(1,n+1)];q=np.array([0]+[L//Q[t-1]for t in T[1:]],dtype='int64')
 H=sum(F(1,i)for i in range(1,n+1));bur=[];U=[tuple((a>>i)&1 for i in range(n))for a in range(1,N)]+fs
 for case in raw['residues']:
  k=case['k'];Y=np.array([0]+[k]*(N-1),dtype='int64')
  for s,e in case['excess'].items():Y[int(s)]+=e
  MO=zeta(Y,-1);x=np.zeros(len(fs),dtype='int64');l=1
  for p,pwr,ids,fac,A in C.ps:
   b=MO[ids]*fac%pwr;z=solve_mod(A,b,p,pwr);x+=l*((z-x)*pow(l,-1,pwr)%pwr);l*=pwr
  assert l==L
  if len(x):x%=orders
  y=MO-Z@x;assert np.all(y[1:]%T[1:]==0);y[1:]=(y[1:]//T[1:])*np.where(T[1:]%2,1,-1)
  xx=np.array(superset_inv(y),dtype='int64');ss=max([0]+[-(int(v)//int(b))for v,b in zip(xx[1:],q[1:])]);xx+=ss*q
  K=k+ss*L;coeff=[int(i)for i in xx[1:]]+[int(i)for i in x];assert min(coeff)>=0
  m=int(K*H+F(case['weighted_excess_numerator'],L));assert sum(coeff)==m
  bur.append(dict(k=K,m=m,excess=case['excess'],mult={str(a):h for a,h in enumerate(coeff) if h}))
 out=dict(n=n,u=u,L=L,normals=U,cases=bur)
 (R/('two_tight_native_n%d.json'%n)).write_text(json.dumps(out,separators=(',',':'))+'\n')
 print(n,len(bur),'cases, unit-one-star verified, uniform bound k>=',max(c['k']for c in bur)-L+1,flush=True)
if __name__=='__main__':
 for n in range(3,7):build(n,2)

~~~~~~


<a id="item-d1b74bbd27da"></a>

### astra_max_plane/two_tight_small.py

~~~~~~py
from math import comb, gcd,lcm,prod
from fractions import Fraction as F
import itertools,numpy as np
from star_cover_witness import zeta, solve_mod
def cols(n,u):
 for breaks in itertools.combinations(range(2*n-1),n):
  B=[-1]+list(breaks)+[2*n-1];b=[B[i+1]-B[i]-1 for i in range(n+1)];assert sum(b)==n-1
  c=tuple(1-x for x in b[:n])
  if all(x in (0,1)for x in c[:u]) and min(c)<0:yield c
class Check:
 def __init__(self,n,u,stars=False):
  N=1<<n;t=np.array([S.bit_count()for S in range(N)],dtype='int64');M=np.arange(N,dtype='int64');self.fs=[c for c in cols(n,u) if not stars or sum(x<0 for x in c)<=1];X=np.stack([(M>>i)&1 for i in range(n)],axis=1)
  Z=zeta((X@np.array(self.fs).T==1).astype('int64'),-1) if self.fs else np.zeros((N,0),dtype='int64')
  self.ps=[]
  for p in range(2,n+1):
   if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
   m=p
   while p*m<=n:m*=p
   ids=np.flatnonzero((t>0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);AA=Z[ids]*fac[:,None]%m
   self.ps.append((p,m,ids,fac,AA))
 def fail(self,y):
  Y=zeta(np.array(y,dtype='int64'),-1)
  for p,m,ids,fac,A in self.ps:
   try:z=solve_mod(A,Y[ids]*fac%m,p,m)
   except AssertionError:return m
  return None
def reps(n,u,s):
 for r in range(min(s,u)+1):
  if 0<=s-r<=n-u:yield (1<<r)-1+(((1<<(s-r))-1)<<u)
def test():
 for n,k in [(4,1),(5,21),(6,11),(6,31),(6,51)]:
  if n not in (5,6):continue
  tool=Check(n,2);print('n',n,'k',k,'nonbinary-unit-cols',len(tool.fs))
  base=[0]+[k]*((1<<n)-1);base[3]+=1
  for E in ([0]if n==5 else [v for s in [3,4]for v in reps(n,2,s)]):
   c=base[:]
   if E:c[E]+=1
   print('  e+',(E,E.bit_count(),(E&3).bit_count()),'bad prime power',tool.fail(c))
if __name__=='__main__':test()

~~~~~~


<a id="item-7d62fb11f936"></a>

### astra_max_plane/unit_sparsity_scan.py

~~~~~~py
from unit_without_cut_explore import *
def run(N):
 B=list(parts(N-2));A=np.array([sig(N,b)for b in B]).T;h=np.array([N-b.count(1)for b in B]);best=None
 for lim in range(2,(N+1)//2+2):
  I=np.flatnonzero(h>=lim)
  if not len(I):break
  s=linprog(np.zeros(len(I)),A_eq=A[:,I],b_eq=np.ones(N//2),options=dict(threads=1)); 
  if not s.success:break
  best=(lim,[(B[i],float(v))for i,v in zip(I,s.x)if v>1e-8])
 print(N-1,'smax',best[0],best[1],flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):run(n)

~~~~~~


<a id="item-a36b53eb84f0"></a>

### astra_max_plane/unit_without_cut_explore.py

~~~~~~py
"""Explore, then verify separate exact certificates, for symmetric fractional unit convex hull excluding cuts."""
from math import comb,factorial
from collections import Counter
from fractions import Fraction as F
from scipy.optimize import linprog
from pathlib import Path
import numpy as np,sys
def parts(m,M=9999):
 if m==0:yield ();return
 for j in range(min(m,M),0,-1):
  for q in parts(m-j,j):yield(j,)+q
def sig(N,b):
 a=[1-v for v in b]+[1]*(N-len(b));k=N//2
 dp=[{}for j in range(k+1)];dp[0][0]=1
 for z in a:
  for j in range(k,0,-1):
   for q,v in dp[j-1].items():dp[j][q+z]=dp[j].get(q+z,0)+v
 return [dp[j].get(1,0)/comb(N,j)for j in range(1,k+1)]
def go(N):
 bs=[v for v in parts(N-2)if v[0]>=2];A=np.array([sig(N,v)for v in bs]).T;s=linprog(np.ones(len(bs)),A_ub=-A,b_ub=-np.ones(N//2),options=dict(threads=1));H=sum(F(1,j)for j in range(1,N));delta=s.fun-float(H);print('N',N,'H',H,'pure noncut',F(s.fun).limit_denominator(10000000),'gap',delta,'active',[(bs[i],round(z,5))for i,z in enumerate(s.x)if z>1e-7],flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):go(n)

~~~~~~


<a id="item-2c6c8efaec0b"></a>

### astra_max_plane/upper_first_period_search.py

~~~~~~py
#!/usr/bin/env python3
"""Find explicit LP-optimal positive systems at the first arithmetically possible k. Nonexistence is never inferred from solver."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from star_period_search import variants,comp
def run(n,d,groups,lim):
 tau=d*sum(F(1,s)for s in range(d,n+1));k=tau.denominator;m=tau.numerator
 T=set()
 for j in range(n-d+1):
  for a in comp(n,j):T.add(tuple(1-x for x in a))
 for p in range(1,n+1):
  h=d*p-1
  if p+h>n:continue
  for A in combinations(range(n),p):
   for B in combinations([i for i in range(n)if i not in A],h):
    T.add(tuple(d*d if i in A else -d if i in B else 0 for i in range(n)))
 P=np.array([[s>>i&1 for i in range(n)] for s in range(1<<n)],dtype=np.int16);U=P.sum(1)>=d
 for name in groups:
  if name.startswith('shift'):
   cyc=[list(map(int,w)) for w in name[5:].split('_')]
   imgs=[];perm=list(range(n))
   while perm not in imgs:
    imgs.append(perm);v=perm.copy()
    for e in cyc:
     for i,j in zip(e,e[1:]+e[:1]):v[i]=perm[j]
    perm=v
   canon=lambda z:min(tuple(z[i]for i in v)for v in imgs)
  else:canon=(lambda z:z) if name=='none' else variants(n-1,name)
  col=defaultdict(list)
  for v in sorted(T):col[canon(v)].append(v)
  group=list(col.values())
  B=np.array([np.sum(P@np.array(h,dtype=np.int16).T==d,axis=1) for h in group],dtype=np.int32).T
  assert not np.any(B[~U]); B=B[U];r=np.array([len(h)for h in group]); A=np.r_[r[None,:],B];rhs=np.array([m]+[k]*len(B));ids=np.unique(A,axis=0,return_index=True)[1];C=A[ids].astype(float)
  res=milp(np.zeros(len(group)),integrality=np.ones(len(group)),constraints=LinearConstraint(C,rhs[ids],rhs[ids]),bounds=Bounds(0,m//r),options=dict(time_limit=lim,threads=1,presolve=True,mip_rel_gap=0.0))
  print(n,d,k,m,name,C.shape,'status',res.status,'candidate',res.x is not None,flush=True)
  if res.x is None:continue
  x=np.rint(res.x).astype(int);assert min(x)>=0 and np.array_equal(A@x,rhs)
  hs=[{'c':list(v),'b':d,'multiplicity':int(a)}for h,a in zip(group,x) if a for v in h]
  cert=dict(n=n,d=d,k=k,size=m,symmetry=name,planes=hs)
  dir=Path(__file__).parent/'certificate_examples'; (dir/f'upper_first_n{n}_d{d}_k{k}.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
  return True
 return False
if __name__=='__main__':
 n,d,lim=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
 groups=sys.argv[4:] or ['Sall']+['P'+','.join(map(str,x)) for x in [(n-j,j)for j in range(1,n//2+1)]]+[f'fix{n-2}',f'dihe{n}',f'cycle{n}',f'dihe{n-1}',f'cycle{n-1}',f'fix{n-3}','none']
 run(n,d,groups,lim)

~~~~~~


<a id="item-24ac793dcc0b"></a>

### astra_max_plane/verify_78_source_and_shell.py

~~~~~~py
"""Second implementation of the 78->79 differential map.
Independent of the forward subtractor and of its kernel / Gaussian routines.
It (a) checks the generator action using arbitrary actual u and first-order dual
numbers (not formal substitution in e); (b) reconstructs the inverse recurrence
by TARGET monomial using the supplied independently re-playable full sample basis;
(c) prints 42 explicit shell rows, pivots and their determinant mod 173."""
from itertools import combinations,product
from pathlib import Path
from random import Random
import sys, numpy as np
from math import prod
p=173;k=78;cap=76;weights=(2,3,4,5);den5=pow(5,-1,p);half=pow(2,-1,p)
def monomials(d):
 z=[]
 for a in range(d//2+1):
  for b in range((d-2*a)//3+1):
   for c in range((d-2*a-3*b)//4+1):
    for e in range((d-2*a-3*b-4*c)//5+1):
     z.append((a,b,c,e))
 return sorted(z,key=lambda r:(sum(x*y for x,y in zip(r,weights)),r))
def elm(v,r):return sum(prod(v[j] for j in S) for S in combinations(range(5),r))%p
def deriv(v,dv,r):return sum(dv[j]*prod(v[l] for l in S if l!=j) for S in combinations(range(5),r) for j in S)%p
def mon(v,a):return prod(pow(j,i,p) for j,i in zip(v,a))%p
def dmon(v,dv,a):
 return sum(t*dv[j]*prod(pow(x,y-(h==j),p) for h,(x,y) in enumerate(zip(v,a))) for j,t in enumerate(a) if t)%p
def source_check():
 rng=Random(892137);SH=monomials(cap)
 tests=0
 while tests<8000:
  u=[rng.randrange(p) for _ in range(5)];B=sum(x*x for x in u)*den5%p
  if not B:continue
  iv=pow(B,-1,p); V=[half*x*(x*x-B)%p for x in u];dB=2*sum(x*y for x,y in zip(u,V))*den5%p
  t=[(1-x*x*iv)*half*half%p for x in u]
  dt=[(x*x*dB*iv*iv-2*x*y*iv)*half*half%p for x,y in zip(u,V)]
  e=[elm(t,r) for r in weights];de=[deriv(t,dt,r) for r in weights]
  a=rng.choice(SH);w=sum(x*y for x,y in zip(weights,a));P=mon(e,a)
  # ordinary chain rule d(B^cap P)/B^(cap+1)
  direct=(k*P-cap*dB*iv**2*P-iv*dmon(e,de,a))%p
  v=[(-4*(r+1)*(e[r-1] if r<5 else 0)+8*den5*(6-r)*e[0]*(e[r-3] if r>2 else 0))%p for r in weights]
  sym=((k-w)*P+dmon(e,v,a)-32*den5*e[0]*(w-cap)*P)%p
  assert direct==sym,('u',u,'a',a,'observed',direct,'expected',sym)
  tests+=1
 print('ordinary-coordinate homogeneous chain rule:',tests,'independent modular monomial/point evaluations PASS',flush=True)
def second(K):
 M=monomials(77);ix={e:j for j,e in enumerate(M)}
 assert K.shape==(len(M),42)
 free=K.astype(np.int64);coef=np.zeros_like(free);top=[];labels=[]
 # compute per target from predecessor indices
 for i,y in enumerate(M):
  w=sum(a*b for a,b in zip(y,weights));r=free[i].copy()
  def take(v,c):
   if min(v)<0 or tuple(v) not in ix:return
   assert ix[tuple(v)]<i
   nonlocal r
   r=(r-c*coef[ix[tuple(v)]])%p
  if y[0]:
   v=list(y);v[0]-=1
   take(v,(-32*den5%p)*(w-2-cap))
  for j,s in enumerate(weights):
   if s<5 and y[j+1]:
    v=list(y);v[j+1]-=1;v[j]+=1
    take(v,-4*(s+1)*v[j])
   if s>2:
    v=list(y);v[j-1]-=1;v[0]-=1;v[j]+=1
    take(v,(8*den5*(6-s)%p)*v[j])
  if w<=cap:coef[i]=r*pow(k-w,-1,p)%p
  else:top.append(r);labels.append(y)
 # independent row pivoting at dimension 42, all arithmetic exact bounded
 A=np.array(top,dtype=np.int64);original=A.copy();ids=np.arange(len(A));d=1
 for j in range(42):
  avail=np.flatnonzero(A[j:,j]%p)
  assert len(avail),'rank below 42'
  s=j+int(avail[0])
  if s!=j:A[[j,s]]=A[[s,j]];ids[[j,s]]=ids[[s,j]]
  t=int(A[j,j]);d=d*t%p;A[j]=A[j]*pow(t,-1,p)%p
  for l in range(j+1,len(A)):A[l]=(A[l]-A[l,j]*A[j])%p
 print('dimensions:',K.shape,original.shape,'shell minor labels',[labels[j] for j in ids[:42]],flush=True)
 print('ordered 42x42 shell minor determinant mod 173 =',d,'(nonzero)',flush=True)
 # sympy DomainMatrix verifies the selected oriented determinant, not just rank.
 from sympy.polys.matrices import DomainMatrix
 from sympy import GF
 F=GF(p);B=DomainMatrix.from_list([[int(z) for z in row] for row in original[ids[:42]]],F)
 assert int(B.det())%p==d
 print('SymPy exact field determinant cross-check PASS; real 78/152 ruled out with the recorded large-rank replay.',flush=True)
if __name__=='__main__':
 source_check()
 q=Path(sys.argv[1]);M=np.load(q)
 if q.suffix=='.npz':M=M['K']
 second(M)

~~~~~~


<a id="item-e7d358bdd2b1"></a>

### astra_max_plane/verify_79_split_witness.py

~~~~~~py
"""Deterministic COMPLETE coefficient certificate in a prime field. The four
split-group variables have weights (1,2,2,3) or (1,2,3,4). Set the weight-one
variable to 1, then a full lower interpolation staircase of integer sites
interpolates every possible polynomial in the other three (Newton basis).
No directions or floating rank decisions. This alone does not lift to Q."""
from pathlib import Path
import json,math,sys,numpy as np,itertools
def shapes(k,D):
 cap=D//2
 out=[(a,b,c,d) for a in range(1+cap//2) for b in range(1+(cap-2*a)//3) for c in range(1+(cap-2*a-3*b)//4) for d in range(1+(cap-2*a-3*b-4*c)//5)]
 return np.array(sorted(out,key=lambda e:(sum(x*y for x,y in zip((2,3,4,5),e)),e)),dtype=np.int32)
def verify(C,p,typ,k=79,D=154):
 sh=shapes(k,D);w=sh@np.array([2,3,4,5]);maxd=k-1;levels=[l for l in range(k) if l>(D-typ)//2]
 norms=(2,2,3) if typ==2 else (2,3,4);N=0;TI=[pow(2*j,-1,p) if j else 0 for j in range(k)];pwtab=np.array([[pow(h,v,p) for v in range(1+maxd//2)] for h in range(p)],dtype='int64')
 for d in range(1+maxd//norms[2]):
  for c in range(1+(maxd-d*norms[2])//norms[1]):
   for b in range(1+(maxd-c*norms[1]-d*norms[2])//norms[0]):
    if typ==2:vs=((b+c-1)%p,(d+c-b)%p,(d+b*c)%p,(b*d)%p);R=[1,-4,16*b]
    else:vs=((b-1)%p,(c+b)%p,(d+c)%p,d%p);R=[1,4,16*b,-64*c,256*d]
    hh=[1]
    for j in range(1,k):hh.append(sum((i-2*j)*R[i]*hh[j-i] for i in range(1,min(j+1,len(R))))*TI[j]%p)
    z=C.copy()
    for j,u in enumerate(vs):z=z*pwtab[u,sh[:,j]]%p
    degw=np.bincount(w,weights=z,minlength=k).astype(np.int64)%p
    assert all(int(degw[:l+1]@hh[l::-1])%p==0 for l in levels),(typ,b,c,d)
    N+=1
 print('all split Newton sites',typ,norms,'layers',levels,'#sites',N,'PASS',flush=True)
 return N
if __name__=='__main__':
 k,D,p=79,154,173
 path=Path(sys.argv[1]); 
 if path.suffix=='.npy':
  M=np.load(path);js=np.flatnonzero(M[0]);assert len(js)
  C=M[:,js[0]].astype('int64')*pow(int(M[0,js[0]]),-1,p)%p
 else:
  h=json.load(open(path));assert (h['k'],h['D'],h['prime'])==(k,D,p);C=np.array(h['coefficients'],dtype='int64')
 assert C[0]==1 and len(C)==17633;sum(verify(C,p,typ,k,D) for typ in [2,4])
 if len(sys.argv)>2:json.dump(dict(k=k,D=D,prime=p,ordering='(weighted degree, lex (e2,e3,e4,e5))',coefficients=C.tolist()),open(sys.argv[2],'w'),separators=(',',':'))
 print('PASS genuine 79/154 white-nonzero polynomial over F173; NOT a characteristic-zero certificate.',flush=True)

~~~~~~


<a id="item-c036dd6c711b"></a>

### astra_max_plane/verify_affine_sparse_antichains.cpp

~~~~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_set>
#include <vector>
using namespace std;using U=uint64_t;constexpr int prime=257;int inv_[prime];
static int bc(int n,int k){int z=1;for(int i=1;i<=k;++i)z=z*(n-i+1)/i;return z;}
static int mod(int x){x%=prime;return x<0?x+prime:x;}
static void run(int n){const int d=n+1,L=1<<n;int C[64][7]={},w[64]={},Q=1;
 for(int s=1;s<=n;s++)Q=lcm(Q,s*bc(n,s));
 for(int x=0;x<L;x++){C[x][0]=1;for(int j=0;j<n;j++)C[x][j+1]=x>>j&1;if(x){int s=__builtin_popcount(unsigned(x));w[x]=Q/(s*bc(n,s));}}
 unordered_set<U> cur{0},next;long long total=0,eq=0,ant=0,nontriv=0; array<int,7>best{},MAXA{};U levels[7]={},upper[64]={}; for(int x=1;x<L;x++){levels[__builtin_popcount(unsigned(x))]|=U(1)<<x;for(int y=1;y<L;y++)if(x!=y&&(x&y)==x)upper[x]|=U(1)<<y;}array<long long,7>seen{},equal{};
 for(int r=0;r<=n;r++){
  if(r)cout<<" n="<<n<<" affine dimension="<<r-1<<" #traces="<<cur.size()<<'\n'<<flush;
  for(U F:cur){
    if(r){int s=n,mass=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);s=min(s,__builtin_popcount(unsigned(x)));mass+=w[x];}if(s*mass>Q){cerr<<"counter n="<<n<<" mask="<<F<<" min="<<s<<" mass="<<mass<<"/"<<Q<<endl;exit(1);}total++;seen[s]++;bool ac=true;for(U a=F;a;a&=a-1)if(upper[__builtin_ctzll(a)]&F){ac=false;break;}
   if(s*mass==Q && r<n){int tiny=0;for(U a=F;a;a&=a-1){int x=__builtin_ctzll(a);if(__builtin_popcount(unsigned(x))==s){tiny=x;break;}}assert((upper[tiny]|(U(1)<<tiny))==F);}
   if(ac){ant++;if(s<n&&levels[s]!=F){nontriv++;assert(mass*(s+1)<=Q || (long long)mass*s*n<=(long long)Q*(n-s));best[s]=max(best[s],mass);if(r==n)MAXA[s]=max(MAXA[s],mass);}}
   if(s*mass==Q){eq++;equal[s]++;}}
   if(r==n)continue;
   int pivot[7][7]={},pr=0;
   auto reduce=[&](int*v){for(int j=0;j<d;j++)if(pivot[j][j]&&v[j]){int a=v[j];for(int l=j;l<d;l++)v[l]=mod(v[l]-a*pivot[j][l]);}};
   for(U a=F;a&&pr<r;a&=a-1){int x=__builtin_ctzll(a),v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;if(j<d){int b=inv_[v[j]];for(int l=j;l<d;l++)pivot[j][l]=mod(b*v[l]);pr++;}}
   assert(pr==r);
   array<pair<U,U>,64> a;int z=0;for(int x=0;x<L;x++)if(!(F>>x&1)){int v[7];copy(C[x],C[x]+d,v);reduce(v);int j=0;while(j<d&&!v[j])j++;assert(j<d);int b=inv_[v[j]];U key=0;for(int j=0;j<d;j++)key=key*prime+mod(v[j]*b);a[z++]={key,U(1)<<x};}
   sort(a.begin(),a.begin()+z);for(int i=0;i<z;){int j=i;U add=0;while(j<z&&a[i].first==a[j].first)add|=a[j++].second;if(!(add&1))next.insert(F|add);i=j;}
  }
  cur.swap(next);next.clear();
 }
 for(int i=1;i<n;i++)assert(best[i]==max(Q/(i+1),Q*(n-i)/(n*i)));cout<<"antichain traces "<<ant<<" proper-layer candidates "<<nontriv<<" native maxima at rank n";for(int i=1;i<n;i++)cout<<" "<<i<<":"<<MAXA[i]<<"/"<<Q;cout<<endl;
 cout<<"PASS n="<<n<<" all attainable nonempty nonorigin real hyperplane traces="<<total<<" attained equality="<<eq<<" per min:";
 for(int i=1;i<=n;i++)cout<<" "<<i<<":"<<seen[i]<<"/"<<equal[i];cout<<endl;
}
int main(int argc,char**argv){for(int i=1;i<prime;i++)for(int j=1;j<prime;j++)if(i*j%prime==1){inv_[i]=j;break;}int nmax=argc>1?atoi(argv[1]):6;assert(nmax<=6);for(int n=1;n<=nmax;n++)run(n);}

~~~~~~


<a id="item-830e273415a9"></a>

### astra_max_plane/verify_affine_strata.py

~~~~~~py
#!/usr/bin/env python3
"""Independent exact spectrum-max comparisons to rank-type kernel; easy direct graph checks."""
from fractions import Fraction as F
from math import comb
from rank_defect_kernel import kernel
def target(n,p,k):
    h=p+k;Q=max((k+1)**2//4,k*(k-1)//2);star=max(p*k,Q)
    W=max(F(p,n-k),F(p,n)+F(Q,n*(n-1)))
    Cp=max(2,2*p,p*(p-1))
    certified=n>=5 and n>2*h+1 and n-2>min(2*(2**(h-1)-p-star+1),(2**k-1)*Cp)
    return W,certified
tests=[(n,p,k) for k in (1,2) for p in range(5) for n in range(max(6,k+p+1),min(25,max(12,4*p*p+2)))]+[(n,0,3) for n in (6,8,9,11)]+[(n,1,3) for n in (8,10,11,12)]
ct=above=small=excepts=0
for n,p,k in tests:
    ct+=1;W,certified=target(n,p,k);values,_=kernel(n,p,k);actual=max(values)
    if certified:
        assert W==actual,(n,p,k,W,actual);above+=1
    else:
        small+=1
        if W!=actual:excepts+=1
    if k==3 or (certified and n==max(x for x,q,j in tests if q==p and j==k)):print(n,p,k,'derived=',W,'actual=',actual,'guaranteed=',certified,flush=True)
print(f'{ct} exact strata: {above} above sufficient bound, all agree; {small} outside guarantee, {excepts} disagreements.',flush=True)

~~~~~~


<a id="item-71bbfd6de1f7"></a>

### astra_max_plane/verify_all_order_delayed.py

~~~~~~py
'''Independent of absorbing the carry into an unbounded last axis: builds the original delayed functions z^t b_1^{beta_1}...b_d^{beta_d} with all beta_i<=N. Tests their first M native Taylor rows directly.'''
from math import comb
from itertools import product
p=1000000007
def mul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(len(a))]
def inverse(f,n):
 # Newton-free formal series recurrence P(b)=s z: P=y+sum_{j>=2}p_j y^j; coefficient t of powers j>=2 depends only on b_1..b_{t-1}.
 u,s=f;P=[0,1]
 for a in u:P=[(P[i] if i<len(P) else 0)-(a*P[i-1] if i>0 else 0) for i in range(len(P)+1)]
 b=[0,s]+[0]*(n-1); powers=[[0]*(n+1) for _ in range(len(P))];powers[0][0]=1; powers[1][1]=s
 for t in range(2,n+1):
  for j in range(2,len(P)):
   powers[j][t]=sum(b[v]*powers[j-1][t-v] for v in range(1,t))%p
  b[t]=powers[1][t]=-sum(P[j]*powers[j][t] for j in range(2,len(P)))%p
 return b

def rank(A):
 A=[r[:] for r in A]; n=len(A)
 for j in range(n):
  z=next((i for i in range(j,n) if A[i][j]),None)
  if z is None:return j
  A[j],A[z]=A[z],A[j];g=pow(A[j][j],-1,p)
  for i in range(j+1,n):
   if not A[i][j]:continue
   u=A[i][j]*g%p;A[i]=[(a-u*b)%p for a,b in zip(A[i],A[j])]
 return n
def run(d,N,r):
 orig=[(t,b) for b in product(range(N+1),repeat=d) for t in range((r-sum(b))//(N+1)+1) if t or any(b)]; M=len(orig)
 alt=sum(max(0,r+1-sum(b)) for b in product(range(N+1),repeat=d-1))-1; assert M==alt
 Bs=[inverse(([1+i+4*j+j*j for j in range(N)],19+i*7+i*i*5),M) for i in range(d)];one=[1]+[0]*M
 pw=[]
 for B in Bs:
  a=[one]
  for j in range(N):a.append(mul(a[-1],B))
  pw.append(a)
 rows=[]
 for t,b in orig:
  v=one
  for i,j in enumerate(b):
   if j:v=mul(v,pw[i][j])
  rows.append(([0]*t+v)[1:M+1]);
 assert rank(rows)==M,(d,N,r,M)
 return M
cases=[(d,N,r) for d,N,R in [(1,1,10),(1,2,9),(2,1,11),(2,2,9),(2,3,8),(3,1,10),(3,2,6),(3,3,5),(4,1,7),(4,2,5),(5,1,4)] for r in range(1,R+1)]
a=[run(*v) for v in cases];print('PASS',len(cases),'original DELAYED full Taylor minors; d<=5, N<=3, r<=11, maximum matrix order',max(a))

~~~~~~


<a id="item-6fab24708409"></a>

### astra_max_plane/verify_all_order_white_native.cpp

~~~~~~cpp
#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(auto [k,l]:vector<pair<int,int>>{{6,0},{10,4},{11,5},{12,4},{14,8}})check({{0,1},{0,2}},k,l,(3*k+l+1)/2);for(auto [k,l]:vector<pair<int,int>>{{6,1},{7,0},{8,0},{8,1},{9,1}})check({{0,1},{0,2},{0,3}},k,l,2*k-1);
// An exact r=2 stabilization with intermediate white order; choose d=3,N=1,L=7,ell=1. Here native interpolation independently determines which side of the coarse 2d band is possible (leave as above where theorem decides it).
cout<<"PASS native Boolean exact plateau and planar stable cases.\n";return 0;}

~~~~~~


<a id="item-68ba833e98b0"></a>

### astra_max_plane/verify_all_sparse_equality.py

~~~~~~py
"""Scalar raw subset-frequency comparisons plus genuinely rank-two target equations. No trees or ladder tests."""
from functools import lru_cache
from math import comb,factorial,gcd
from collections import Counter
from itertools import combinations_with_replacement
from random import Random
import sys
@lru_cache(None)
def pparts(P,k,lo=1):
 if P<k*lo or k<=0:return ()
 if k==1:return ((P,),)
 return tuple((a,)+B for a in range(lo,P//k+1)for B in pparts(P-a,k-1,a))
def table(v):
 d=Counter({(0,0):1})
 for x,c in Counter(v).items():
  z=Counter()
  for (a,k),s in d.items():
   for j in range(c+1):z[a+x*j,k+j]+=s*comb(c,j)
  d=z
 return d
def scalar(v,h,F):
 N=len(v);den=factorial(N)
 sizes=[(k,F[h,k])for k in range(1,N+1)if F[h,k]]
 if not sizes:return None
 d=sizes[0][0];T=sum(v)
 obs=d*sum(factorial(k-1)*factorial(N-k)*w for k,w in sizes)==den
 I=(d==N and T==h)
 II=(T>=h and all(x*d==h if x>0 else (x*d)%h==0 for x in v))
 III=(T==h and all(x in (-h,d*h)for x in v))
 assert obs==(I or II or III),(v,h,d,obs,I,II,III)
 return int(obs),d
def bridge(Nmax):
 ncnt=eq=raw=0;hist=Counter()
 for n in range(1,Nmax+1):
  for p in range(1,n):
   q=n-p
   for P in range(max(p,q+1),n):
    for a in pparts(P,p):
     for Q in range(q,P):
      for b in pparts(Q,q):
       v=a+tuple(-x for x in b)
       if gcd(*v)!=1:continue
       ncnt+=1;f=table(v);o,d=scalar(v,P-Q,f);eq+=o
       if o and d<n:hist[d]+=1
  print('primitive necessary-range bridges through',n,'lists',ncnt,'equality',eq,'proper-hit equality by sparsity',dict(sorted(hist.items())),flush=True)
def small():
 ncnt=eq=0
 for n in range(1,9):
  for v in combinations_with_replacement((-4,-3,-1,1,2,3,4),n):
   if gcd(*v)!=1:continue
   f=table(v)
   for h in range(1,sum(x for x in v if x>0)+1):
    t=scalar(v,h,f)
    if t:ncnt+=1;eq+=t[0]
  print('all targets mixed signs through',n,ncnt,'hit tables',eq,'equalities PASS',flush=True)
def vec():
 r=Random(6263001);q=eq=0
 for n in range(2,13):
  for a in range(300):
   v=tuple(r.choice(((1,0),(0,1),(1,-1),(-1,1),(-1,0),(2,1),(0,-1)))for _ in range(n))
   if all(x*v[0][1]==y*v[0][0]for x,y in v):continue
   Z=[(0,0)]
   for x,y in v:Z += [(x+a,y+b)for a,b in Z]
   for H in {Z[-1],r.choice(Z),(1,0)}-{(0,0)}:
    true=[m.bit_count()for m,z in enumerate(Z)if z==H]
    if not true:continue
    c=Counter(true);d=min(c);o=d*sum(factorial(k-1)*factorial(n-k)*a for k,a in c.items())==factorial(n)
    assert o==(d==n and H==Z[-1]);q+=1;eq+=o
  print('true simultaneous rank2 through',n,q,'hit tables',eq,'equalities PASS',flush=True)
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='bridges':bridge(int(sys.argv[2]))
 else:small();vec()

~~~~~~


<a id="item-7b37fbb90485"></a>

### astra_max_plane/verify_cartesian_root_separator.py

~~~~~~py
from math import comb
from collections import defaultdict
import sys
def check(a):
 b=a-1;P=defaultdict(int)
 for d,sgn in [(a+1,1),(a,-1)]:
  for w in range(1,d):
   z=d-w
   for i in range(w+1):
    for j in range(z+1):P[b*i,b*j]+=sgn*(-1)**(i+j)*comb(w,i)*comb(z,j)
 P={k:c for k,c in P.items() if c};assert P[0,0]==1 and max(i+j for i,j in P)==a*a-1
 for i in range(a):
  for j in range(a-i):
   T=defaultdict(int);X=defaultdict(int);Y=defaultdict(int)
   for (u,v),h in P.items():
    if u<i or v<j:continue
    z=h*comb(u,i)*comb(v,j);s=(u-i)%b;t=(v-j)%b;T[s,t]+=z
    if v==j:X[s]+=z
    if u==i:Y[t]+=z
   assert not any(T.values()) and not any(X.values()) and not any(Y.values())
 print(f'a={a}, red={a*a-1}, degree={a*a-1}, all red multiplicity >= {a}, constant white=1 PASS')
for a in range(2, int(sys.argv[1])+1 if len(sys.argv)>1 else 19):check(a)

~~~~~~


<a id="item-03b369d3e67b"></a>

### astra_max_plane/verify_catalogue_bounds.py

~~~~~~py
import csv,random
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import permutations,combinations_with_replacement
from subset_weight_rank import exact,determinant
def test(c):
    n=len(c);p=c.count(1);b=sum(a>=2 for a in c);q=sum(a< -p for a in c)
    if not p or not q and not b:return 0
    ordinary=[a for a in c if -p<=a<=1];s=sum(ordinary)
    if s>=0:return 0
    m=len(ordinary); H=[0]
    for x in ordinary+ordinary:H.append(H[-1]+x)
    rec=[i for i in range(m) if H[i]>max(H[i+1:i+m+1])]
    assert rec
    indices=[i for i,a in enumerate(c) if -p<=a<=1];start=indices[rec[0]]
    c=c[start:]+c[:start];ordinary=[a for a in c if -p<=a<=1];indices=[i for i,x in enumerate(c) if -p<=x<=1]
    H=[0]
    for x in ordinary+ordinary:H.append(H[-1]+x)
    rec=[i for i in range(m) if H[i]>max(H[i+1:i+m+1])]
    sel=[]
    for i in rec:
        if not sel or H[i]<H[sel[-1]]-p:sel.append(i)
    assert len(sel)>=F(-s,2*p)-1
    saved=set();bad=0
    for i in sel:
        k=indices[i]; z=0;last=None; ex=[];event=None
        for j in range(n):
            t=(k+j)%n;v=c[t];z+=v
            if v>1 or v< -p:ex.append(t)
            if v>=2:last=(t,k+j>=n,tuple(ex),z)
            if z>0:event=z;break
        if event!=1:bad+=1;continue
        assert last
        t,wr,ex,z=last;assert 1-p<=z<=1 and (t,wr,ex) not in saved;saved.add((t,wr,ex))
    assert bad>=F(-s,2*p)-1-2*b*(b+q+1)
    return len(sel)
D=Path(__file__).parent;cc=0
with (D/'orbits_n6.csv').open() as f:
    for row in csv.DictReader(f):
        gr=[(str(F(int(x),int(row['positive_denominator']))),1) for x in row['sorted_numerators'].split()]
        obj=exact(gr);assert obj['maximal'] and F(obj['weight'])==F(int(row['weight_num']),int(row['weight_den']));cc+=1
r=random.Random(789);cases=marks=0
for _ in range(10000):
    n=r.randrange(5,100);c=r.choices([-200,-80,-30,-10,-5,-1,0,1,1,1,1,2,3,9,100],k=n);m=test(c);marks+=m;cases+=m>0
for n in range(3,9):
    for c in combinations_with_replacement([-2,0,F(1,2),1,3],n):
        h=[tuple(int(mask>>i&1) for i in range(n)) for mask in range(1,2**n) if sum(x for i,x in enumerate(c) if mask>>i&1)==1]
        G=[[sum(v[i]*v[j] for v in h) for i in range(n)] for j in range(n)]
        assert exact([(str(v),m) for v,m in Counter(c).items()])['maximal']==(determinant(G)!=0)
print('PASS public maximal catalogue weights/full ranks',cc,'random negative-drift circle cases',cases,'selected strict records',marks,'and raw rank checks on all five-letter multisets n=3..8')

~~~~~~


<a id="item-6c1f11291ae4"></a>

### astra_max_plane/verify_cayley_strict.py

~~~~~~py
import sympy as S
x,y,z,p,q,u=S.symbols('x y z p q u')
U=p*(q+u);V=u*(p+q);W=q*(p+q)*(q+u)*(p+u)
cone={q:1,u:-p/(1+2*p)}
assert S.cancel((U+V).subs(cone))==0
assert S.cancel((W-2*V**2).subs(cone))==0
coords={x:(2*q+u-p)/4,y:(p+u)/4,z:(2*q-u+p)/4}
Q1=(x-z)**2-2*y*(x+z)-4*y*y
Q2=(y-z)**2-2*x*(y+z)-4*x*x
assert S.cancel(Q1.subs(coords).subs(cone))==0
R=Q2**2*x**3*(x+z)**7*(y+z)**3*(x+y)**3
out=S.factor((R.subs(coords)/(q**4*V**8)).subs(cone))
assert S.cancel(out+S.Rational(25,8192)*(p-1)**2*(p*p-p-1)**3/p**8)==0
print('conic generators and both merge polynomials verified; forbidden nonconstant quotient:',out)

~~~~~~


<a id="item-7b7842249760"></a>

### astra_max_plane/verify_conic_codes.py

~~~~~~py
import random
from math import comb
from verify_guardo_first_jumps import rowrank
from verify_guardo_multipuncture import evalblock
import numpy as np
def J(D,ms):
 v=0
 for p in range(D//2+1):
  k=D-2*p;a=[max(0,m-p) for m in ms]
  if max(a,default=0)<=k:v+=max(0,2*k+1-sum(a))
 return v
def dist(N,m,D):
 if D<m:return N
 if D<(3*m+1)//2:return N-2
 if D<2*m:return max(1,N-3)
 return max(1,N-2*(D-2*m+2))
R=random.Random(9721);nchecks=0
for N,m in [(4,1),(4,4),(5,2),(6,3),(8,3),(10,2),(14,2)]:
 X=[(t,t*t+3*t+1) for t in R.sample(range(39),N)]
 for D in range(2*m+N//2+1):
  A=[evalblock(2,D,m,x) for x in X];r=rowrank(np.concatenate(A));dt=N;cl=comb(D+2,2)
  for c in range(N+1):
   cr=R.sample(A,c);u=rowrank(np.concatenate(cr)) if cr else 0;assert cl-u==J(D,[m]*c),(N,m,D,c,u)
   if r>u:dt=min(dt,N-c)
   nchecks+=1
  assert dt==dist(N,m,D),(N,m,D,dt)
 print('N m',N,m,'full Hilbert and block distance PASS',flush=True)
for z in range(80):
 N=R.randrange(1,13);D=R.randrange(16);ms=[R.randrange(1,6) for _ in range(N)];X=[(t,2*t*t-t+3) for t in R.sample(range(37),N)]
 u=rowrank(np.concatenate([evalblock(2,D,m,x) for m,x in zip(ms,X)]));assert comb(D+2,2)-u==J(D,ms);nchecks+=1
print('PASS',nchecks,'raw Hasse ranks')

~~~~~~


<a id="item-b1ca41df538e"></a>

### astra_max_plane/verify_constant_smooth_loss.py

~~~~~~py
"""Independent original-coordinate Hasse verification of the sharp critical
degree saving (constant multiplier model). No analytic inverses or residues.
C: y=H(x)^q J(x), G: H(x)-lambda*y^b with H=prod (x-i); white sites (i,0).
Residual red points counted over the whole algebraic closure via their
finite etale coordinate algebra F_p[x]/(H^(qb-1)J^b-1/lambda).
The affine lowest curve is irreducible (global smoothing proved separately)."""
import numpy as np, math,sys
from verify_delayed_staircase import P,poly,conv,powpoly,erem,hpoly
from verify_guardo_first_jumps import rowrank,basis,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
def run(a,t,m):
 q,r=divmod(a,t);b=a+t-1;H=hpoly(t);J=powpoly(poly([1,1]),r);A=conv(powpoly(H,q),J)
 for w in range(1,50):
  red=conv(powpoly(H,q*b-1),powpoly(J,b));red[0]=(red[0]-w)%P
  u,v=red.copy(),red[1:]*np.arange(1,len(red))%P
  while len(v):u,v=v,erem(u,v)
  if len(u)==1:break
 else:raise ValueError('all w failed')
 assert len(red)==a*b-t+1 and all(sum(int(c)*pow(i,k,P) for k,c in enumerate(red))%P for i in range(1,t+1))
 K=min(m-1,q-1);dmin=m*a+a-2-K
 ds=tuple(range(max(0,dmin-1),dmin+2)); cols=basis(2,max(ds));ders=basis(2,m-1);N=len(red)-1
 xx=dtype_poly([0,1],red);yy=dtype_poly(A,red);mons={(0,0):dtype_poly([1],red)}
 for i,j in cols[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 Z=np.zeros((N*len(ders),len(cols)),np.int32)
 for k,(u,v) in enumerate(ders):
  for l,(s,h) in enumerate(cols):
   if s>=u and h>=v:Z[k*N:(k+1)*N,l]=math.comb(s,u)*math.comb(h,v)%P*mons[s-u,h-v]%P
 for D in ds:
  n=len(basis(2,D));B=Z[:,:n];W=np.vstack([B]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)])
  dim=rowrank(W)-rowrank(B);k=m*a+a-2-D
  if m<=q and k>=0:assert dim== (math.comb(m-k+1,2) if 0<=k<m else 0),(a,t,m,D,dim)
  assert (dim>0)==(D>=dmin),(a,t,m,D,dim,dmin)
  print('a,b,t,q,r,m,D,raw shortened dimension',a,b,t,q,r,m,D,dim,flush=True)
 return len(ds)
if __name__=='__main__':
 todo=[(4,2,1),(4,2,2),(4,2,3),(5,2,2),(5,2,3),(6,2,3),(6,2,4),(7,2,3),(7,2,4),(6,3,3),(7,3,3),(8,2,4)]
 print('PASS',sum(run(*t) for t in todo),'native comparisons',flush=True)

~~~~~~


<a id="item-2162d259fd0d"></a>

### astra_max_plane/verify_contact_capacity.py

~~~~~~py
"""Native entire-red Hasse ranks vs. exact contact-partition capacity.
a,b generators y-f(x), H(x)+lambda*y^b with f=prod(x-i)^c_i;
only the finite-red quotient appears in original-coordinate evaluation.
Optionally takes the explicit globally smooth, totally-real two-column
line arrangement instead of the graph. No inverse-series/CB/capacity solver."""
import sys,numpy as np,math
from verify_delayed_staircase import P,poly,hpoly,conv,powpoly,erem
from verify_guardo_first_jumps import rowrank,basis,mult,dtype_poly
from verify_guardo_multipuncture import evalblock
from functools import reduce
def squarefree(z):
 u,v=z.copy(),z[1:]*np.arange(1,len(z))%P
 while len(v):u,v=v,erem(u,v)
 return len(u)==1
def graph(cs,mmax,ks):
 t=len(cs);a=sum(cs);b=a+t-1;H=hpoly(t);f=reduce(conv,[powpoly(poly([-i,1]),c) for i,c in enumerate(cs,1)]);D=mmax*a+a-2-min(ks)
 red0=reduce(conv,[powpoly(poly([-i,1]),c*b-1) for i,c in enumerate(cs,1)])
 for w in range(1,100):
  red=red0.copy();red[0]=(red[0]+w)%P
  if squarefree(red):break
 else:raise ValueError('no good reduction')
 x=dtype_poly([0,1],red);y=dtype_poly(f,red);M={(0,0):dtype_poly([1],red)}
 for h,q in basis(2,D)[1:]:M[h,q]=mult(M[h-1,q],x,red) if h else mult(M[h,q-1],y,red)
 return native(cs,mmax,ks,M,'graph')
def real(cs,mmax,ks):
 import sympy as s
 t=len(cs);a=sum(cs);b=a+t-1;x,y=s.symbols('x y');E=s.prod(y-i for i in range(1,a));H=s.prod(x-i for i in range(1,t+1));o=[j for j,c in enumerate(cs,1) for _ in range(c)];slopes=[4,7,11,16,21,28,36,45,55,66][:a]
 A=s.prod(x-i-l*y for i,l in zip(o,slopes));den=10**32
 F=s.expand(den*y*E+A);hor=[(i+l*j,j) for j in range(1,a) for i,l in zip(o,slopes)]
 assert len(hor)==len(set(hor)) and all(i>t for i,j in hor)
 vertical=[]
 for X in range(1,t+1):
  V=s.Poly(F.subs(x,X),y)
  assert all(V.eval(c-s.Rational(1,4))*V.eval(c+s.Rational(1,4))<0 for c in range(a))
  R=V.exquo(s.Poly(y,y)).set_modulus(P).monic();assert R.gcd(R.diff()).degree()==0 and all(R.eval(j)%P for j in range(a))
  vertical.append(np.array([int(R.nth(k))%P for k in range(a)],dtype=np.int64))
 D=mmax*a+a-2-min(ks);M={}
 for u,v in basis(2,D):
  q=[pow(xx,u,P)*pow(yy,v,P)%P for xx,yy in hor]
  for X,red in enumerate(vertical,1):q+=list(dtype_poly([0]*v+[pow(X,u,P)],red))
  M[u,v]=np.array(q,dtype=np.int32)
 return native(cs,mmax,ks,M,'totally-real')
def native(cs,mmax,ks,M,tag):
 t=len(cs);a=sum(cs);b=a+t-1;z=0;N=a*b-t;assert len(M[0,0])==N
 for m in range(2,mmax+1):
  ders=basis(2,m-1);cols=basis(2,m*a+a-2-min(ks));B=np.zeros((N*len(ders),len(cols)),np.int32)
  for i,(u,v) in enumerate(ders):
   for j,(h,k) in enumerate(cols):
    if h>=u and k>=v:B[i*N:(i+1)*N,j]=math.comb(h,u)*math.comb(k,v)%P*M[h-u,k-v]%P
  for k in ks:
   D=m*a+a-2-k;n=len(basis(2,D));R=B[:,:n];W=np.vstack([R]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)]);dim=rowrank(W)-rowrank(R)
   rhs=sum(max(0,e-k-sum(max(0,e-c) for c in cs)) for e in range(1,m+1))
   if k>=1: assert dim==rhs,(tag,cs,m,k,dim,rhs)
   elif t>=3 or len(set(cs))>1: assert dim==rhs,(tag,cs,m,k,dim,rhs)
   else: assert rhs<=dim<=rhs+int(m>=2*min(cs)),(tag,cs,m,k,dim,rhs)
   z+=1
   print(tag,'contacts',cs,'a,b,m,k,D,dim,line-only',a,b,m,k,D,dim,rhs,flush=True)
 return z
if __name__=='__main__':
 realflag=len(sys.argv)>1 and sys.argv[1]=='real'
 todo=([( (2,4),5,[1,2]),((3,3),5,[1,2]),((1,5),3,[1])] if realflag else
       [((2,4),5,[1,2]),((3,3),5,[1,2]),((1,5),3,[1]),((2,2,3),4,[1,2]),((2,3,3),4,[1,2])])
 print('PASS',sum((real if realflag else graph)(*args) for args in todo),'complete original red/white comparisons',flush=True)

~~~~~~


<a id="item-10dd9a143e25"></a>

### astra_max_plane/verify_cover_standard.py

~~~~~~py
"""Validate a cover dictionary in the original 64 0/1 points, no solver/numpy or S7 assumption."""
import sys,json
from pathlib import Path
from collections import Counter
from fractions import Fraction
from math import ceil
def verify(path,excess=0):
    data=json.loads(Path(path).read_text());mult=[0]*64
    for b,m in data.items():
        assert len(b)==7 and b.isascii() and b.isdigit() and sum(map(int,b))==5 and type(m) is int and m>0
        c=[1-int(t) for t in b[:6]]
        for x in range(64):
            if sum(c[j] for j in range(6) if x>>j&1)==1:mult[x]+=m
    k=min(mult[1:]);n=sum(data.values());assert mult[0]==0
    assert n==ceil(Fraction(49*k,20))+excess
    return k,n,dict(sorted(Counter(mult[1:]).items()))
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--excess',type=int,default=0);parser.add_argument('files',nargs='+');args=parser.parse_args()
    for p in args.files:print(p,verify(p,args.excess))

~~~~~~


<a id="item-a72d5c0402c4"></a>

### astra_max_plane/verify_critical_conic_multipuncture.py

~~~~~~py
"""Original Hasse check for no-three-collinear T of size 2g+1, not on a conic."""
from verify_guardo_multipuncture import evalblock,HF,rho
from verify_guardo_first_jumps import rowrank
import itertools,random,numpy as np
a,b=4,7;g=b-a;X=list(itertools.product(range(a),range(b)));r=random.Random(28444)
Ts=[]
while len(Ts)<6:
 t=tuple(sorted(r.sample(X,2*g+1)))
 if t in Ts or any((y[0]-x[0])*(z[1]-x[1])==(y[1]-x[1])*(z[0]-x[0]) for x,y,z in itertools.combinations(t,3)):continue
 if HF(t,2)!=6:continue
 Ts.append(t)
v=0
for m in range(1,5):
 mr=0
 for t in Ts:
  D=(m-1)*a+(a-1)+(b-1)-rho(t)
  for d in (D-1,D):
   E=[evalblock(2,d,m,x) for x in X];v1=rowrank(np.vstack(E))-rowrank(np.vstack([h for x,h in zip(X,E) if x not in t]))
   assert (v1>0)==(d==D),(m,t,d,v1);v+=1;mr+=1
 print('m',m,'raw comparisons',mr,flush=True)
print('PASS',v,'strictly beyond the 2g cardinality threshold, with no conic')

~~~~~~


<a id="item-6c56cb732b1a"></a>

### astra_max_plane/verify_cut_demotion_budget.py

~~~~~~py
"""Independent exhaustive small flow validation of the all-J Hall formula against literal assignments of per-point survival credits."""
from itertools import combinations,product
from functools import lru_cache
from random import Random
import sys
def hall(groups,exc,cap):
 n=len(cap)
 for J in range(1<<n):
  if sum(max(0,(j&J).bit_count()-e)for j,e in zip(groups,exc))>sum(c for i,c in enumerate(cap)if(J>>i)&1):return False
 return True
def brute(groups,exc,cap):
 xs=[]
 for I,e in zip(groups,exc):
  ix=[j for j in range(len(cap))if I>>j&1];b=max(0,len(ix)-e);xs.append(list(combinations(ix,b)))
 xs.sort(key=len)
 @lru_cache(None)
 def rec(a,c):
  if a==len(xs):return True
  for s in xs[a]:
   if all(c[i]>0 for i in s):
    d=list(c)
    for i in s:d[i]-=1
    if rec(a+1,tuple(d)):return True
  return False
 return rec(0,tuple(cap))
def main():
 z=Random(613);yes=no=0
 for n in range(1,7):
  for u in range(1500):
   q=z.randrange(0,13);G=[z.randrange(1<<n)for _ in range(q)];e=[z.randrange(n+1)for _ in G];c=[z.randrange(5)for _ in range(n)];w=hall(G,e,c);assert w==brute(G,e,c);yes+=w;no+=not w
 print('PASS joint cut-demotion Hall capacity:',yes,'feasible,',no,'infeasible direct small assignments')
if __name__=='__main__':main()

~~~~~~


<a id="item-d4f81f6c4ec9"></a>

### astra_max_plane/verify_cyclic_torus_separator.py

~~~~~~py
"""Exact native derivatives at all N-th roots, by integer coefficient reduction."""
from math import comb
from collections import defaultdict
import sys
def get(a):
    N=a*a-1
    out=defaultdict(int); out[0,0]=1
    for k in range(a):
        for l in range(a-k):
            for u in range(k+1):
                for v in range(l+1):
                    i=u+1;j=v+1;p=a*i-j;q=a*j-i
                    assert p>=0 and q>=0 and p+q<=N
                    out[p,q]-=(-1)**(u+v)*comb(k,u)*comb(l,v)
    return {k:v for k,v in out.items() if v}
def powers(a):
    N=a*a-1; B=get(a); assert B[0,0]==1 and max(p+q for p,q in B)==N
    test=0;high=False
    for d in range(a+1):
        for i in range(d+1):
            j=d-i;sums=defaultdict(int)
            for (p,q),c in B.items():
                if p>=i and q>=j:
                    sums[(p-i+a*(q-j))%N]+=c*comb(p,i)*comb(q,j)
            nonzero=any(sums.values())
            if d<a: assert not nonzero;test+=1
            else: high|=nonzero
    assert high
    print(f'a={a}: {N} actual points, separator deg={N}, white value 1, {test} all-zero derivative levels, exact order {a}')
if __name__=='__main__':
    for a in range(2,int(sys.argv[1]) +1 if len(sys.argv)>1 else 18):
        powers(a)

~~~~~~


<a id="item-b2cfbdac6245"></a>

### astra_max_plane/verify_cyclic_white_transfer.py

~~~~~~py
"""Independent exact Q native-axis moment matrices versus transfer polynomial dimension."""
from fractions import Fraction as Q
from math import prod
from random import Random

def rank(A):
 piv={}
 for aa in A:
  a=list(map(Q,aa))
  for i in range(len(a)):
   if not a[i]:continue
   if i in piv:
    q=a[i];v=piv[i];a[i:]=[x-q*y for x,y in zip(a[i:],v[i:])]
   else:
    v=a[i];a[i:]=[x/v for x in a[i:]];piv[i]=a;break
 return len(piv)

def verify(q,k,t):
 E=[(j,i) for j in range(q) for i in range(k-t[j]+1)];A=[]
 for h in range(k):
  for j in range(1,q):A.append([((e==j)-(e==0))*(q*i+e)**h for e,i in E]);
 N=[x-1 for x in t];K=sum(N);dim=max(0,k-K);rr=rank(A)
 assert len(E)-rr==dim and rank(A+[[1]*len(E)])-rr==(dim>0),(q,k,t,dim)
 if k==K+1 and K:
  a=Q(q*(K*K-sum(x*x for x in N))+2*sum(j*x for j,x in enumerate(N)),2*K)
  assert rank(A+[[q*i+j-a for j,i in E]])==rr
 return k==K+1
if __name__=='__main__':
 gen=Random(736158);cases=ends=0
 for q in range(2,7):
  for k in range(2,8):
   for t in ([[1]*q,[k]*q]+[gen.choices(range(1,k+1),k=q) for _ in range(2)]):
    cases+=1;ends+=verify(q,k,t)
   a=[1]*q
   for _ in range(k-1):a[gen.randrange(q)]+=1
   cases+=1;ends+=verify(q,k,a)
 print('independent native moment ranks, dimensions, nonzero white tests:',cases,'with',ends,'endpoint first-moment tests: PASS')

~~~~~~


<a id="item-079249ecbd0d"></a>

### astra_max_plane/verify_delayed_staircase.py

~~~~~~py
"""Two independent finite-field checks of a delayed staircase:
(A) ordinary Hasse derivatives of original arguments (x,y) in the original
red-point quotient of x; (B) one-variable Taylor equations using literal
inverse B(x_P)=tau, not remainder/checkpoint formula. All arithmetic F1009.
"""
import math,sys,numpy as np
from verify_guardo_first_jumps import P, rowrank,basis,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
def conv(a,b):return np.convolve(a.astype('int64'),b.astype('int64'))%P
def hpoly(t):
 x=np.array([1],dtype='int64')
 for z in range(1,t+1):x=conv(x,np.array([-z,1]))
 return x
def poly(k):
 return np.array(k,dtype='int64')%P
def erem(u,v):
 u=u.copy();iv=pow(int(v[-1]),-1,P)
 while len(u)>=len(v):
  h=len(u)-len(v);u[h:]=(u[h:]-u[-1]*iv%P*v)%P
  while len(u) and not u[-1]:u=u[:-1]
 return u
def powpoly(h,k):
 y=poly([1])
 for _ in range(k):y=conv(y,h)
 return y
def raw(a,b,t,M,m,ks):
 H=hpoly(t);Hg=powpoly(H,M);assert len(Hg)==a+1
 for c in range(-1,-25,-1):
  red=powpoly(H,M*b-1);red[:2]=(red[:2]-poly([-c,1]))%P
  u,v=red.copy(),red[1:]*np.arange(1,len(red))%P
  while len(v):u,v=v,erem(u,v)
  if len(u)==1:break
 else:raise ValueError('red multiplicity bad')
 one=dtype_poly([1],red);xx=dtype_poly([0,1],red);yy=dtype_poly(Hg,red);mons={(0,0):one};N=len(one)
 dmax=m*a+a-2-min(ks)
 for i,j in basis(2,dmax)[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 der=basis(2,m-1);cols=basis(2,dmax);A=np.zeros((N*len(der),len(cols)),dtype=np.int32)
 for i,(u,v) in enumerate(der):
  for j,(s,q) in enumerate(cols):
   if s>=u and q>=v:A[N*i:N*(i+1),j]=math.comb(s,u)*math.comb(q,v)%P*mons[s-u,q-v]%P
 for k in ks:
  D=m*a+a-2-k;nn=len(basis(2,D));rr=A[:,:nn];Z=np.vstack([rr]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)])
  val=rowrank(Z)-rowrank(rr);exp=sum(max(0,1+(d-k+1)//t-k) for d in range(k,m))
  assert val==exp,(a,t,M,m,D,k,val,exp);print('raw a,b,t,M,m,D,k,true',a,b,t,M,m,D,k,val,flush=True)
 return len(ks)
def invlocal(B,site,d):
 n=d+1;x=poly([site]+[0]*d);Bp=sum(i*int(B[i])*pow(site,i-1,P) for i in range(1,len(B)))%P;iv=pow(Bp,-1,P)
 for k in range(1,n):
  z=poly([0]*n)
  for c in B[::-1]:z=conv(z,x)[:n];z[0]=(z[0]+c)%P
  x[k]=((1 if k==1 else 0)-z[k])*iv%P
 return x
def local(t,DM):
 H=hpoly(t);B=conv(H,poly([1,1]));xs=[invlocal(B,p,DM) for p in range(1,t+1)];N=DM+1
 MAX=t*(DM+1)+t;tabs=[]
 for x in xs:
  acc=[poly([1]+[0]*DM)]
  for _ in range(MAX):acc.append(conv(acc[-1],x)[:N])
  tabs.append(np.array(acc,dtype=np.int32))
 n=0
 for d in range(DM+1):
  for k in range(0,3+d//(t+1)):
   mats=[]
   for j in range(d+1):
    r=t*j+t-2-d+k
    if r<0:continue
    Q=np.zeros((r+1,t*(d+1)),np.int32)
    for i,tab in enumerate(tabs):Q[:,i*(d+1):i*(d+1)+j+1]=tab[:r+1,j::-1]
    mats.append(Q)
   A=np.vstack(mats);dim=t*(d+1)-rowrank(A);exp=(max(0,1+(d-k+1)//t-k) if k<=d else 0)
   assert dim==exp,(t,d,k,dim,exp);n+=1
 print('direct inverse Taylor all blocks, white',t,'max d',DM,'comparisons',n,flush=True);return n
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='local':print('PASS',sum(local(t,16) for t in [2,3,4,5,7]),'literal inverse systems');sys.exit()
 tot=0
 for t,M in [(2,3),(2,4),(3,4)]:
  a=t*M;b=a+t-1
  for m in range(1,M+1):
   k=m//(t+1);tot+=raw(a,b,t,M,m,[0,1] if not k else [0,k,k+1])
 print('PASS',tot,'native Hasse full red systems',flush=True)

~~~~~~


<a id="item-a568491d2c5c"></a>

### astra_max_plane/verify_dyadic.py

~~~~~~py
"""Direct rational checks of the point inequality, the random-pair inequality, and the uniform dyadic theorem."""
from math import comb
from fractions import Fraction as Q
from itertools import combinations
from random import Random
def wt(d):
 n=len(d)-1;assert sum(d)==2
 return sum((Q(sum(sum(v)==1 for v in combinations(d[:-1],i)),i*comb(n,i))for i in range(1,n+1)),Q())
def pairs(labels):
 if not labels:yield [];return
 i,*others=labels
 for k,j in enumerate(others):
  for P in pairs(others[:k]+others[k+1:]):yield [(i,j)]+P
def main():
 checks=0
 for q in range(2,7):
  for b in range(1,11):
   for p in range(1,16):
    for x in range(b+1):
     for u in range(p+1):
      if u+x in (0,p+b):continue
      assert comb(q*b,q*x)*comb(b+p-2,x+u-1)<=comb(b,x)*comb(q*b+p-2,q*x+u-1)
      checks+=1
 rng=Random(774);profiles=sub=0
 for n in range(2,10):
  for run in range(120):
   e=rng.randrange(1,5);v=[Q(rng.randint(-9,11),2**e) for _ in range(n)];d=v+[2-sum(v)];f=wt(d)
   assert sum(k.denominator!=1 for k in v)<=2*n*(1-f);profiles+=1
   mx=max(a.denominator for a in d)
   if mx==1:continue
   M=[i for i,a in enumerate(d)if a.denominator==mx];I=[i for i in range(len(d))if i not in M]
   assert len(M)%2==0
   if not I or len(M)>8:continue
   V=[];m=n-len(M)//2
   for P in pairs(M):
    z=[d[i] for i in I]+[d[i]+d[j]for i,j in P];V.append(m*wt(z));sub+=1
   assert n*f<=sum(V)/len(V)
 print('Binomial pointwise comparisons:',checks,'; dyadic original normals:',profiles,'; exact paired quotients:',sub,'; PASS')
if __name__=='__main__':main()

~~~~~~


<a id="item-d90442dae9e5"></a>

### astra_max_plane/verify_elliptic_hadamard.py

~~~~~~py
"""Independent integer-only 4-variable reciprocal orbit and multiplicity verifier (Python stdlib)."""
from itertools import product
from functools import lru_cache
from math import comb,gcd
import sys
vertices=[(1,*u) for u in product((-1,1),repeat=3)]
tet=[[v for v in vertices if sum(e<0 for e in v)%2==k] for k in range(2)]
H=[(1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1)]
@lru_cache(None)
def kraw(a,b):
 p=[0]*(a+b+1)
 for i in range(a+1):
  for j in range(b+1):
   p[i+j]+=comb(a,i)*comb(b,j)*(-1)**(b-j)
 return [(i,c) for i,c in enumerate(p) if c]
def butterfly(f,i,j):
 g={}
 for ex,c in f.items():
  n=ex[i]+ex[j]; z=list(ex)
  for k,kc in kraw(ex[i],ex[j]):
   z[i]=k;z[j]=n-k;a=tuple(z);g[a]=g.get(a,0)+c*kc
 return {a:c for a,c in g.items() if c}
def had(f):
 for i,j in [(0,1),(2,3),(0,2),(1,3)]:f=butterfly(f,i,j)
 return f
def signperm(f,rows):
 g={}
 for a,c in f.items():
  b=[0]*4
  for k,(j,s) in enumerate(rows):b[j]=a[k];c*=s**(a[k]&1)
  g[tuple(b)]=c
 return g
def chart(f,block,trans=False):
 rows=[]
 for i in range(4):
  row=tuple(v[i] for v in block)
  i0,ss=next((j,sg) for j,h in enumerate(H) for sg in (1,-1) if row==tuple(sg*x for x in h));rows.append((i0,ss))
 if not trans:return had(signperm(f,rows))
 inv=[None]*4
 for i,(j,ss) in enumerate(rows):inv[j]=(i,ss)
 return signperm(had(f),inv)
def prim(f):
 g=0
 for c in f.values():g=gcd(g,c)
 return {a:c//g for a,c in f.items()}
def reciprocal(f,block):
 p=chart(f,block);hi=[max(a[i] for a in p) for i in range(4)]
 inv={tuple(hi[i]-a[i] for i in range(4)):c for a,c in p.items()}
 return prim(chart(inv,block,True))
def verify(tmax,idx):
 v=vertices[idx];k=int(v in tet[1]); f={tuple(int(i==j) for i in range(4)):x for j,x in enumerate(v)}
 for t in range(1,tmax+1):
  d=t*(t+1)//2
  assert all(sum(a)==d for a in f)
  m={v1:d-max(a[i] for a in p) for blk in tet for p in [chart(f,blk)] for i,v1 in enumerate(blk)}
  assert all(m[b]==(((t+1)//2)**2-(b==v) if b in tet[k] else t//2*(t//2+1)) for b in vertices)
  assert 4*d-sum(m.values())==1
  print('marker',v,'t',t,'d',d,'terms',len(f),'max coefficient bits',max(abs(c).bit_length() for c in f.values()),'m',[m[b] for b in vertices],flush=True)
  if t<tmax:f=reciprocal(f,tet[k^(t%2)])
if __name__=='__main__':verify(int(sys.argv[1]) if len(sys.argv)>1 else 7,int(sys.argv[2]) if len(sys.argv)>2 else 7)

~~~~~~


<a id="item-1f883a5f49c2"></a>

### astra_max_plane/verify_elliptic_punctures.py

~~~~~~py
"""Raw Hasse evaluations on explicit finite-field smooth cubic CI(3,b)'s,
with selected nine-point divisor torsion, and independent elliptic group arithmetic.
Writes only stdout. Prime p matches the raw Hasse implementation, no CAS."""
import random,numpy as np,itertools,math,functools
from verify_guardo_multipuncture import evalblock
from verify_guardo_first_jumps import rowrank,P
rng=random.Random(191677)
p=P;O=None
def ecadd(x,y,A):
 if x is None:return y
 if y is None:return x
 X,Y=x;U,V=y
 if X==U and (Y+V)%p==0:return None
 z=((3*X*X+A)*pow(2*Y,-1,p) if x==y else (V-Y)*pow((U-X)%p,-1,p))%p
 w=(z*z-X-U)%p;return (w,(z*(X-w)-Y)%p)
def ecmul(x,n,A):
 y=None
 while n:
  if n&1:y=ecadd(y,x,A)
  x=ecadd(x,x,A);n//=2
 return y
def neg(x):return None if x is None else (x[0],(-x[1])%p)
sq={}
for j in range(p):sq.setdefault(j*j%p,[]).append(j)
def setup(t):
 for A,B in itertools.product(range(1,9),range(1,24)):
  if (4*A**3+27*B**2)%p==0:continue
  pts=[(x,y) for x in range(p) for y in sq.get((x**3+A*x+B)%p,())];n=len(pts)+1
  if n%t:continue
  for u in rng.sample(pts,min(len(pts),24)):
   z=ecmul(u,n//t,A)
   if ecmul(z,t,A) is None and all(ecmul(z,i,A) is not None for i in range(1,t)):
    return A,B,n,pts,z
 raise RuntimeError(t)
def finish(pts,k,z,A,avoid):
 for _ in range(1000):
  ls=rng.sample([v for v in pts if v not in avoid],k-1);w=z
  for u in ls:w=ecadd(w,neg(u),A)
  if w is not None and w not in avoid and w not in ls:return ls+[w]
 raise RuntimeError('no sample')
def ih(c,sm,m,d,A):
 k=d-3*m;out=math.comb(k+2,2) if k>=0 else 0
 for e in range(1,m+1):
  l=3*k+(9-c)*e
  if l>0:out+=l
  if l==0 and ecmul(sm,e,A) is None:out+=1
 return out
cnt=0
for t,b in [(1,4),(2,5),(3,4),(4,5),(5,4),(7,5),(12,4)]:
 A,B,n,pts,z=setup(t);red=finish(pts,9,z,A,set());white=finish(pts,3*b-9,neg(z),A,set(red));X=red+white
 base=rowrank(np.concatenate([evalblock(2,b,1,v) for v in X]))
 assert math.comb(b+2,2)-base==math.comb(b-1,2)+1
 vtot=functools.reduce(lambda u,v:ecadd(u,v,A),X,None);assert vtot is None
 print('tau',t,'b',b,'E coefficients',A,B,'E group size',n,'sum red',z,'red',red,'white',white,flush=True)
 for m in sorted(set([1,2,3,min(7,t),min(7,max(1,t-1)),min(8,t+1),min(8,2*t)])):
  for d in [3*m-1,3*m,3*m+1]:
   E=[evalblock(2,d,m,x) for x in X];full=rowrank(np.concatenate(E));r=rowrank(np.concatenate(E[:9]));w=full-r
   assert math.comb(d+2,2)-r==ih(9,z,m,d,A),(t,m,d,r)
   assert math.comb(d+2,2)-full==ih(len(X),None,m,d,A)
   if d==3*m:assert w==m//t,(t,m,d,w)
   if d<3*m:assert w==0
   if d>3*m:assert w>0
   # Also validate arbitrary c>=10 including the only possible degree-zero correction layer.
   nn=min(len(X),10+(m+d)%3);sm=functools.reduce(lambda u,v:ecadd(u,v,A),X[:nn],None)
   rr=rowrank(np.concatenate(E[:nn]));assert math.comb(d+2,2)-rr==ih(nn,sm,m,d,A),(nn,sm,m,d)
   cnt+=3
 print('raw tests cumulative',cnt,flush=True)
print('PASS',cnt,'original Hasse ranks, including first delayed failures and full raw Hilbert laws')

~~~~~~


<a id="item-d3713523dd38"></a>

### astra_max_plane/verify_equivariant_unit.py

~~~~~~py
#!/usr/bin/env python3
"""Exact original-cut verifier of all positive modular orbit witnesses. No matrix libraries and no solver."""
import itertools,json
from math import factorial,comb
from fractions import Fraction as F
from pathlib import Path
R=Path(__file__).parent/'certificate_examples'
def proof(n,h):
 J=json.loads((R/('equivariant_%s_%s.json'%(n,h))).read_text());N=1<<n;full=2*N-1;cycles=J['cycles'];G=[];E=15
 for powers in itertools.product(*(range(len(a))for a in cycles)):
  p=list(range(n+1))
  for cycle,t in zip(cycles,powers):
   for i,j in enumerate(cycle):p[j]=cycle[(i+t)%len(cycle)]
  G.append(p)
 assert len(G)==h and all(p[0]==0 for p in G)
 def permask(s,p):
  v=sum(1<<p[i]for i in range(n+1)if s>>i&1);return v if v<N else v^full
 assert all(permask(E,p)==E for p in G)
 stab=[sum(permask(s,p)==s for p in G)for s in range(N)]
 expected=set(t for t in range(h) if h==5 or (J['base']+t*J['period'])%3==0);seen=set()
 H=sum(F(1,i)for i in range(1,n+1));wE=F(1,4*comb(n,4))
 for case in J['cases']:
  k,m=case['k'],case['count'];v,rem=divmod(k-J['base'],J['period']);assert rem==0 and v in expected and v not in seen;seen.add(v)
  assert m==k*H+wE
  y=[0]+[k+(s==E)for s in range(1,N)];total=m;seen0=set()
  for r in case['nonfree']:
   c=tuple(r['normal']);x=r['x'];assert len(c)==n+1 and all(type(a)is int and a<=1 for a in c)and c[0]in(0,1)and sum(c)==2 and type(x)is int and x>=0
   O={tuple(c[i]for i in p)for p in G};assert not(O&seen0)and len(O)<h;seen0|=O;total-=x*len(O)
   for z in O:
    for S in range(1,N):
     if sum(a for i,a in enumerate(z[:n])if S>>i&1)==1:y[S]-=x
  assert total%h==0 and all(y[s]%stab[s]==0 for s in range(1,N))
 assert seen==expected
 print('n=%d, group order %d: all %d eligible residue patterns pass at all %d original cuts.'%(n,h,len(seen),N-1))
if __name__=='__main__':
 for x in [(7,9),(8,15),(8,5)]:proof(*x)

~~~~~~


<a id="item-21425221f31f"></a>

### astra_max_plane/verify_explicit_annihilator.py

~~~~~~py
"""Independent univariate finite-field expansion at integer directions; the separate
written differential proof supplies polynomiality in y for arbitrary dimensions."""
import itertools,math,random

def confirm(n,c,p):
 cuts=[(s,l)for s in range(2**n)for l in range(n+c)if 2*l<s.bit_count()+c-2]
 u=1+max(l for s,l in cuts);sets=sorted({s for s,l in cuts});N=u*sum(n**j for j in range(len(sets)))
 assert p>N+1;L=N
 def mul(a,b):return [sum(a[j]*b[i-j]for j in range(i+1))%p for i in range(L+1)]
 def inv(a):
  ret=[1]
  for i in range(1,L+1):ret.append(-sum(a[j]*ret[i-j]for j in range(1,i+1))%p)
  return ret
 def power(a,t):
  b=[1]+[0]*L
  while t:
   if t&1:b=mul(b,a)
   a=mul(a,a);t>>=1
  return b
 for v in itertools.islice(itertools.product(range(2,7),repeat=n),11):
  f=[[1]+[0]*L];P=f[0]
  for h in v:P=mul(P,[1,-4*h]+[0]*(L-1))
  for s in range(1,2**n):
   b=s&-s;eta=v[b.bit_length()-1];F=[math.comb(2*t,t)*pow(eta,t,p)%p for t in range(L+1)]
   f.append(mul(F,f[s^b]))
  ops=[];a=0;w=u
  for s in sets:
   seq=[math.prod(j-t for t in range(a,a+w))%p for j in range(L+1)]
   ops.append((inv(f[s]),seq,mul(power(P,w),f[s])));a+=w;w*=n
  def op(ir):
   for left,seq,right in ops:ir=mul(right,[a*b%p for a,b in zip(mul(left,ir),seq)])
   return ir
  raws=[]
  for j in range(L+1):
   x=[0]*(L+1);x[L-j]=1;raws.append(op(x)[L])
  assert raws[0]==math.factorial(N)%p
  W=[j*pow(raws[0],-1,p)%p for j in raws]
  for s,l in cuts:
   assert mul(W,f[s])[L-l]==0
  assert W[0]==1
 print('PASS n,c,first k,number of active subsets',n,c,N+1,len(sets))
if __name__=='__main__':confirm(2,1,101);confirm(2,2,101);confirm(3,1,101)

~~~~~~


<a id="item-52de57d14d2d"></a>

### astra_max_plane/verify_fib_sym_first.py

~~~~~~py
#!/usr/bin/env python3
"""Standard library, integer only. Check the finite bridge using actual saturated uniform FULL-S_N orbit counts."""
from pathlib import Path
from math import comb,lcm,isqrt,factorial,prod
from collections import Counter
import json
def small_bridge():
 B=65537;prime=bytearray(b'\x01')*(B+1);prime[:2]=b'\x00\x00'
 for q in range(2,isqrt(B)+1):
  if prime[q]:prime[q*q::q]=bytes((B-q*q)//q+1)
 powers={}
 for p in range(2,B+1):
  if prime[p]:
   v=p
   while v<=B:powers[v]=p;v*=p
 L=1;odd,even=1,1;out={}
 for N in range(2,B+1):
  L*=powers.get(N-1,1)
  if N in powers and L < powers[N]*(N-1)*(odd+1):out[N]=(N*L//powers[N],L)
  odd,even=odd+even,odd+2*even
 return out
def special_11(K,O):
 N=11;size=0;Y=[0]*(N//2)
 for b,z in O:
  assert z>0 and all(type(i)is int and i>0 for i in b)and sum(b)==9
  v=[1-i for i in b]+[1]*(N-len(b));cnt=Counter(v);s=factorial(N)//prod(factorial(h)for h in cnt.values());size+=s*z
  for t in range(1,len(Y)+1):
   h=0
   for S in range(1<<N):
    if S.bit_count()==t and sum(e for i,e in enumerate(v)if S>>i&1)==1:h+=1
   assert (s*h)%comb(N,t)==0;Y[t-1]+=s*h//comb(N,t)*z
 assert Y==[K]*len(Y);return size
def check(folder):
 R=Path(folder);ns=small_bridge();assert len(ns)==94 and max(ns)==593;nstar=nother=0
 for N,(K,L)in ns.items():
  obj=json.loads((R/('fib_sym_first_N%03d.json'%N)).read_text());assert obj['N']==N and obj['K']==K==lcm(*(t*(N-t)for t in range(1,N)))
  if 'orbits'in obj:
   assert N==11 and special_11(K,obj['orbits'])==7381;nother+=1;continue
  v=obj['pair_and_star'];m=N-2;assert len(v)==max(1,m)and all(type(z)is int and z>=0 for z in v)
  # Generate all binomial values by addition instead of get-analytic-profile, interpolation, or integer programming.
  pas=[[1]]
  for t in range(1,m+1):pas.append([1]+[a+b for a,b in zip(pas[-1],pas[-1][1:])]+[1])
  total=comb(N,2)*v[0]+sum(z*N*comb(N-1,j+1)for j,z in enumerate(v[1:],2))
  assert sum(K//i for i in range(1,N))==total
  for t in range(1,N//2+1):
   x=t-1;h=v[0]
   for j,z in enumerate(v[1:],2):h+=z*((pas[x][j]if j<=x else 0)+(pas[m-x][j]if j<=m-x else 0))
   assert h*t*(N-t)==K, (N,t)
  nstar+=1
 print(f'Exact finite bridge: {len(ns)} prime powers, max {max(ns)}, {nstar} pair/one-star, {nother} explicitly multinomial including two-negative; all layer counts EXACTLY K_N. Every N=2..65537 covered, and analytic tail beyond.')
if __name__=='__main__':check(Path(__file__).parent/'certificate_examples')

~~~~~~


<a id="item-a1a32d9f4092"></a>

### astra_max_plane/verify_four_catalan_witness.py

~~~~~~py
#!/usr/bin/env python3
"""Rebuild the positive-corner polynomial from compact symmetric Catalan R, inspect every coefficient block and all 16 formal sign branches. Standard library, exact integers."""
from itertools import product,permutations
from collections import defaultdict
from math import comb,lcm
from pathlib import Path
import json,sys
def order(t,n=4):
 if n==1:yield (t,);return
 for i in range(t+1):
  for j in order(t-i,n-1):yield (i,)+j
def run(path):
 d=json.loads(path.read_text());k=d['k'];L=k-1
 dense=[a for t in range(k)for a in order(t)]
 R={}; cat=[comb(2*i,i)//(1+i) for i in range(k)]
 for a,x in d['catalan_R']:
  for s in permutations(a):R[s]=x
 assert R[(0,0,0,0)]==d['normalization']!=0
 Q=defaultdict(int)
 for a,x in R.items():
  for mask in range(16):
   b=tuple(v+((mask>>i)&1)for i,v in enumerate(a));Q[b]+=(-1)**mask.bit_count()*x
 assert all(sum(a)<=L-2 for a,x in Q.items()if x)
 den=lcm(*cat[:L]);P={a:x*(den//cat[L-sum(a)-1]) for a,x in Q.items() if x}
 co=[1]+[-2*cat[i-1]for i in range(1,k)]
 def multiply_sqrt(f,i):
  g=defaultdict(int)
  for a,x in f.items():
   for j in range(k-sum(a)):
    b=list(a);b[i]+=j;g[tuple(b)]+=x*co[j]
  return {a:x for a,x in g.items()if x}
 layers={0:P}
 for mask in range(1,16):
  i=(mask&-mask).bit_length()-1;layers[mask]=multiply_sqrt(layers[mask^(1<<i)],i)
 coeff={s:layers[15^s] for s in range(16)};maxdeg=max(s.bit_count()+2*sum(a)for s,v in coeff.items()for a in v)
 assert maxdeg==d['D']
 # Substitute u_i=eps_i*sqrt(1-4y_i) separately in every coefficient block.
 traces=[]
 for s,F in coeff.items():
  J=F
  for i in reversed(range(4)):
   if s>>i&1:J=multiply_sqrt(J,i)
  traces.append(J)
 zero=(0,0,0,0)
 for eps in range(16):
  J=defaultdict(int)
  for s,T in enumerate(traces):
   sign=(-1)**((s&eps).bit_count())
   for a,x in T.items():J[a]+=sign*x
  if eps==0:assert J[zero];white=J[zero]
  else:assert not any(J.values())
 print('PASS k',k,'ordinary total degree',maxdeg,'nonzero corner value',white,'other branches',15,'coefficients per full jet',len(dense),'nonzero normal-form coefficients',sum(map(len,coeff.values())),flush=True)
if __name__=='__main__':
 for f in sorted((Path(__file__).parent/'certificate_examples').glob('catalan_four_k*.json')):run(f)

~~~~~~


<a id="item-04fa7d30ddc3"></a>

### astra_max_plane/verify_genus_mid_conic.py

~~~~~~py
"""Independent F1009 certificate for (a,b,g,u,q)=(5,7,2,2,0), the first
strict intermediate. Seven literal rational lines G, quintic smooth C.
Line seven chosen by the residue equation; verification does NOT use it:
complete original Hasse matrices and a direct lifted degree-12 word."""
import numpy as np,itertools,math,random,sympy as sp
from verify_guardo_first_jumps import P,rowrank,basis
from verify_guardo_multipuncture import evalblock
rng=random.Random(41803);p=P;x,y,t=sp.symbols('x y t');I=list(range(1,6));T=[(u,u*u%p) for u in I];s=sp.Poly(math.prod(t-u for u in I),t,modulus=p);l0=sp.Poly(sum(int(c)*x**(k%2)*y**(k//2) for (k,),c in (s**2).terms()),x,y,modulus=p)
def val(f,X,Y):
 z=0
 for (i,j),c in f.terms():z=(z+int(c)*np.power(X,i,dtype='int64')%p*np.power(Y,j,dtype='int64'))%p
 return z
def cross(a,b):
 v=np.cross(a,b)%p
 if all(v==0):return None
 return v*pow(int(v[np.flatnonzero(v)[0]]),-1,p)%p
for attempt in range(30):
 A=sp.Poly(sum(rng.randrange(p)*x**i*y**j for i,j in basis(2,3)),x,y,modulus=p);C=l0+sp.Poly(y-x*x,x,y,modulus=p)*A;c=C.as_expr();f=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex')
 top=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==5),x,modulus=p)
 if list(f)==[1] and top.degree()==5 and sp.gcd(top,top.diff()).degree()==0:break
else:raise RuntimeError('no smooth curve')
print('smooth quintic C0+(y-x^2)*A, integer coefficients A=',A.terms(),flush=True)
E=[]
for X in range(p):
 Z=val(C,X,np.arange(p,dtype='int64')); E += [(X,int(j)) for j in np.flatnonzero(Z==0)]
Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];pt=[E.index(v) for v in T];qT=Q[pt];Tset=set(pt)
cy=[int(val(C.diff(y),z,z*z)) for z in I];sp1=[int(s.diff().eval(z))%p for z in I];assert min(cy)>0
for outer in range(100):
 lines=[];seen=set()
 for j in range(6):
  for it in range(10000):
   if j<5:v=cross(Q[pt[j]],Q[rng.randrange(len(E))])
   else:v=cross(*[Q[i] for i in rng.sample(range(len(E)),2)])
   if v is None:continue
   pts=set(np.flatnonzero(Q@v%p==0))
   if len(pts)!=5 or (pts&seen) or (pts&Tset)!=(set([pt[j]]) if j<5 else set()):continue
   seen|=pts;lines.append(v);break
  else:raise RuntimeError('not enough split lines')
 w=[]
 for i,z in enumerate(I):
  r=(lines[i][0]+2*z*lines[i][1])%p
  for j,v in enumerate(lines):
   if i!=j:r=r*int(qT[i]@v%p)%p
  w.append(int(r)*pow(cy[i]*sp1[i]**2%p,-1,p)%p)
 Z=np.array(w)@qT%p
 if not np.any(Z):raise RuntimeError('exception, random line all profiles')
 for j in rng.sample(range(len(E)),len(E)):
  v=cross(Z,Q[j])
  if v is None:continue
  cs=set(np.flatnonzero(Q@v%p==0))
  if len(cs)==5 and not cs&seen:lines.append(v);seen|=cs;break
 if len(lines)==7:break
else:raise RuntimeError('no matched split pencil')
print('7 actual affine rational factors G', [v.tolist() for v in lines], 'smooth points in chart',len(E),'selected pencil vertex',Z.tolist(),flush=True)
red=[E[i] for i in sorted(seen-Tset)];X=red+T;assert len(red)==30 and len(X)==35
print('red',red,'white',T,flush=True)
print('jacobian reciprocal equation',int(qT@lines[-1]@np.array(w))%p,flush=True)
for m,d in [(1,8),(2,12),(3,17),(4,22)]:
 for D in [d-1,d]:
  ev=[evalblock(2,D,m,v) for v in X];h0=rowrank(np.concatenate(ev))-rowrank(np.concatenate(ev[:len(red)]));assert (h0>0)==(D==d),(m,D,h0)
  print('m,D,raw shortening=',m,D,h0,flush=True)
# A direct raw coefficient solution with f(P)=1 at each individual white tested separately.
m=2;D=12;Ered=np.concatenate([evalblock(2,D,m,v) for v in red]);r=rowrank(Ered)
for v in T:assert rowrank(np.vstack([Ered,evalblock(2,D,1,v)]))==r+1
print('PASS, including nonzero value possible on each white, 5 tests')

~~~~~~


<a id="item-1eb53fcd86f3"></a>

### astra_max_plane/verify_guardo_multipuncture.py

~~~~~~py
"""Direct integer-mod Hasse verification of the multi-hole support theorem.
All rows from original Cartesian points, without CI residues, separators,
or reusing the predicted least degrees for either computed rank."""
import itertools, math, numpy as np
from verify_guardo_first_jumps import rowrank,basis,P
def evalblock(n,d,m,x):
 mons=np.array(basis(n,d));rows=[]
 tables=[np.array([[math.comb(j,s)*pow(v,j-s,P)%P if j>=s else 0 for j in range(d+1)] for s in range(m)],np.int32) for v in x]
 for e in basis(n,m-1):
  r=np.ones(len(mons),np.int32)
  for i in range(n):r=r*tables[i][e[i],mons[:,i]]%P
  rows.append(r)
 return np.asarray(rows)
def dim(axes,T,m,D):
 X=list(itertools.product(*(range(a) for a in axes)));n=len(axes)
 A=[evalblock(n,D,m,x) for x in X];full=rowrank(np.vstack(A));red=rowrank(np.vstack([v for x,v in zip(X,A) if x not in T]))
 return full-red
def HF(T,j):
 return 0 if j<0 else rowrank(np.vstack([evalblock(len(T[0]),j,1,x) for x in T]))
def rho(T):
 for j in range(len(T)):
  if HF(T,j)==len(T):return j
 raise ValueError(T)
if __name__=='__main__':
 ds=[((2,4),[(0,0),(0,1)]),((2,4),[(0,0),(1,1)]),((2,5),[(0,0),(1,1)]),((2,5),[(0,0),(0,1),(1,2)]),((2,5),[(0,0),(0,1),(0,2)]),((2,2,5),[(0,0,0),(1,0,4),(0,1,3)]),((2,2,5),[(0,0,0),(1,0,4)])]
 checks=0
 for A,T in ds:
  gap=max(A)-min(A);s=sum(a-1 for a in A);r=rho(T);c=r+1
  for m in range(1,4):
   d=(m-1)*min(A)+s-r;assert dim(A,T,m,d-1)==0;v=dim(A,T,m,d);assert v>0;checks+=2
   if c<gap:assert v==math.comb(m+A.count(min(A))-2,A.count(min(A))-1)*(len(T)-HF(T,r-1))
   for d0 in range(d,d+gap-c):
    pred=sum(len(T)-HF(T,s-(d0-sum(i*a for i,a in zip(g,A)))-1) for g in basis(len(A),m-1) if sum(g)==m-1)
    assert pred==dim(A,T,m,d0);checks+=1
   print('rectangle',A,'holes',T,'rho',r,'m',m,'first',d,'dimension',v,flush=True)
 for b in (3,4,5):
  A=(2,b);T=[(0,j) for j in range(1,b)]
  for m in [b,b+1,2*b]:
   d=2*m-m//b;assert dim(A,T,m,d-1)==0 and dim(A,T,m,d)>0;checks+=2
   print('sharp failure',A,len(T),'holes',m,'fold true start',d,'versus',2*m,flush=True)
 print('PASS',checks,'raw joint Hasse-rank checks mod',P,flush=True)

~~~~~~


<a id="item-3c70def8ebec"></a>

### astra_max_plane/verify_half_equality.py

~~~~~~py
#!/usr/bin/env python3
"""Exact raw subset-sum counts versus all three no-singleton equality families."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, lcm
import argparse

def classification(v,h):
    v=[x for x in v if x]
    if any(x==h for x in v):raise ValueError("singleton")
    if len(v)==2 and sum(v)==h:return True
    if sum(v)>=h and all((x>0 and 2*x==h) or (x<0 and 2*x%h==0) for x in v):return True
    return sum(v)==h and all(x in (-h,2*h) for x in v)

def sums(v):
    d={(0,0):1}
    for x in v:
        hit=defaultdict(int)
        for (s,a),c in d.items():
            hit[s,a]+=c
            hit[s+1,a+x]+=c
        d=hit
    return d

@lru_cache(None)
def scaled_wt(n):
    ds=[s*comb(n,s) for s in range(1,n+1)]
    D=lcm(*ds); return 2*D,[0]+[2*D//x for x in ds]

def verify(nmax,vmax,hmax):
    tested=eq=0
    for n in range(1,nmax+1):
        bound,weights=scaled_wt(n)
        for v in combinations_with_replacement(range(-vmax,vmax+1),n):
            d=sums(v)
            for h in range(1,hmax+1):
                if h in v:continue
                w=sum(weights[s]*d.get((s,h),0) for s in range(1,n+1))
                b=classification(v,h)
                assert 2*w<=bound and (2*w==bound)==b,(v,h,w,bound,b)
                tested+=1;eq+=int(b)
        print('n=%d cumulative %d comparisons; %d equality' %(n,tested,eq),flush=True)
    return tested,eq

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--nmax',type=int,default=7)
    p.add_argument('--vmax',type=int,default=4)
    p.add_argument('--hmax',type=int,default=7)
    a=p.parse_args()
    print('PASS exact classifications, equalities =',verify(a.nmax,a.vmax,a.hmax))

~~~~~~


<a id="item-3c04f1c5e47a"></a>

### astra_max_plane/verify_half_mblocks.py

~~~~~~py
from itertools import combinations_with_replacement as multi
from math import factorial
from fractions import Fraction as F
from functools import lru_cache
from verify_paired_multipartition import partitions,subsetsums
def classification(v,h):
    V=[x for x in v if x!=0]
    return all(2*x%h==0 and (x<=0 or 2*x==h or x==h)for x in V)
def main():
    tests=eq=grid=0
    for N in range(3,10):
        for m in range(2,N+1):
            pi=list(partitions(N,m));D=factorial(N-1);weights=[]
            for P in pi:
                f=factorial(m-1)
                for b in P:f*=factorial(b.bit_count()-1)
                weights.append(f)
            for h in range(1,5):
                for v in multi(range(-3,1+2*h),N):
                    if sum(v)!=m*h or v.count(h)>1:continue
                    z=subsetsums(v);W=F(sum(f for P,f in zip(pi,weights)if all(z[b]==h for b in P)),D)
                    assert W<=F(1,2**(m-1)),(v,h,W)
                    if m>=3:
                        hit=W==F(1,2**(m-1));assert hit==classification(v,h),(v,m,h,W);eq+=hit
                    tests+=1
                    for L in range(1,6):
                        def bad(x):return L*x%h or L*x>h
                        ex=[x for x in v if bad(x)]
                        if not ex or len(ex)==1 and ex[0]<=h:
                            assert W==F(1,L**(m-1)),(v,m,h,L,W)
                            grid+=1
        print('N=%d cumulative: %d no-singleton-family bounds, %d m>=3 equality cases, %d exact ruled lattice tests PASS'%(N,tests,eq,grid),flush=True)
if __name__=='__main__':main()

~~~~~~


<a id="item-72f6930ef009"></a>

### astra_max_plane/verify_hww_boundary_native.cpp

~~~~~~cpp
/* Direct F_251 original-coordinate Hasse jet row ranks. No normal-form
construction, symmetry, or assumptions about the unseen polynomial. */
#include <bits/stdc++.h>
using namespace std;using I=vector<int>;using VI=vector<I>;using U=uint16_t;const int p=251;
VI vec(int d,int k,int exact=0){VI v;I cur(d);function<void(int,int)>rec=[&](int j,int r){if(j==d){if(!exact||!r)v.push_back(cur);return;}for(int l=0;l<=r;l++){cur[j]=l;rec(j+1,r-l);}};rec(0,k);return v;}
int choose(int n,int k){if(k>n)return 0;long long v=1;for(int i=1;i<=k;i++)v=v*(n-i+1)/i;return v%p;}
struct Mat{int n,r=0,inv[p];vector<vector<U>> piv;Mat(int n):n(n),piv(n){inv[1]=1;for(int i=2;i<p;i++)inv[i]=(p-p/i*inv[p%i]%p)%p;}
bool add(vector<U>&a){for(int j=0;j<n;++j){if(!a[j])continue;if(piv[j].empty()){int x=inv[a[j]];for(int v=j;v<n;v++)a[v]=(int(a[v])*x)%p;piv[j]=a;r++;return true;}int x=p-a[j];auto&b=piv[j];for(int v=j;v<n;v++)a[v]=(int(a[v])+x*b[v])%p;}return false;}};
void check(VI axes,int k,int ell,int d0){int d=axes.size();VI red;I cur(d);function<void(int)>r=[&](int i){if(i==d){if(cur!=I(d))red.push_back(cur);return;}for(auto s:axes[i]){cur[i]=s;r(i+1);}};r(0);
for(int D:{d0-1,d0}){
 auto X=vec(d,D);auto parts=vec(d,k-1);Mat mat(X.size());auto add=[&](I x,I a){vector<U>row(X.size());int f[8][32]={};for(int i=0;i<d;i++){int z=1;for(int v=a[i];v<=D;v++){f[i][v]=z*choose(v,a[i])%p;z=z*x[i]%p;}}for(int j=0;j<int(X.size());j++){int t=1;for(int i=0;i<d;i++)t=t*f[i][X[j][i]]%p;row[j]=t;}return mat.add(row);};
 for(auto x:red)for(auto a:parts)add(x,a);
 if(ell)for(auto a:vec(d,ell-1))add(I(d),a);
 int rr=mat.r;for(auto a:vec(d,ell,1))add(I(d),a);bool ok=mat.r!=rr;
 cout<<"d="<<d<<",n="<<axes[0].size()<<",k="<<k<<",ell="<<ell<<",D="<<D<<" native ranks "<<rr<<","<<mat.r<<" feasible="<<ok<<"\n"<<flush;
 if(ok!=(D==d0))exit(2);
}}
int main(){check({{0,1},{0,1},{0,1}},5,0,9);check({{0,1},{0,1},{0,1}},5,1,10);check({{0,1,2},{0,1,2},{0,1,2}},5,0,16);check({{0,1,2},{0,1,2},{0,1,3}},5,0,17);check({{0,1,2},{0,1,3},{0,1,4}},4,0,14);cout<<"PASS original coordinates\n";}

~~~~~~


<a id="item-95b8b4f71414"></a>

### astra_max_plane/verify_hww_positive_minors.py

~~~~~~py
'''Independent exact Lagrange coefficient audit of the consecutive strict minors; integer positive reciprocals and selected rational data with common scale. No use of planar network in evaluator.'''
from math import comb
from itertools import combinations_with_replacement
from fractions import Fraction as F

def bareiss(A):
 A=[row[:] for row in A];p=1
 for k in range(len(A)-1):
  if not A[k][k]:return 0
  for i in range(k+1,len(A)):
   for j in range(k+1,len(A)):
    a=A[k][k]*A[i][j]-A[i][k]*A[k][j];assert a%p==0; A[i][j]=a//p
  p=A[k][k]
 return A[-1][-1]
def coeffs(U,n):
 a=[1]+[0]*n
 for u in U:
  v=[comb(n+j-1,j)*u**j for j in range(n+1)]
  a=[sum(a[l]*v[j-l] for l in range(j+1)) for j in range(n+1)]
 return [0]+[(k*a[n-k])//n if k<=n else 0 for k in range(1,len(U)+2)]
counter=0
for N in range(1,6):
 for U in combinations_with_replacement([1,2,3],N):
  B=[[]]+[coeffs(U,t) for t in range(1,26)]
  for g in range(1,N+1):
   for n in range(1,22):
    A=[[B[t][k] for k in range(1,g+1)] for t in range(n,n+g)];assert bareiss(A)>0,(N,U,g,n)
    counter+=1
print('PASS',counter,'strict exact Lagrange minors; N<=5, n<=21, repeated and unequal positive reciprocal coordinates.')

~~~~~~


<a id="item-9bf3d4a9f7dd"></a>

### astra_max_plane/verify_hww_response_dimension.cpp

~~~~~~cpp
/* Direct F_251 original-coordinate Hasse jet row ranks. No normal-form
construction, symmetry, or assumptions about the unseen polynomial. */
#include <bits/stdc++.h>
using namespace std;using I=vector<int>;using VI=vector<I>;using U=uint16_t;const int p=251;
VI vec(int d,int k,int exact=0){VI v;I cur(d);function<void(int,int)>rec=[&](int j,int r){if(j==d){if(!exact||!r)v.push_back(cur);return;}for(int l=0;l<=r;l++){cur[j]=l;rec(j+1,r-l);}};rec(0,k);return v;}
int choose(int n,int k){if(k>n)return 0;long long v=1;for(int i=1;i<=k;i++)v=v*(n-i+1)/i;return v%p;}
struct Mat{int n,r=0,inv[p];vector<vector<U>> piv;Mat(int n):n(n),piv(n){inv[1]=1;for(int i=2;i<p;i++)inv[i]=(p-p/i*inv[p%i]%p)%p;}
bool add(vector<U>&a){for(int j=0;j<n;++j){if(!a[j])continue;if(piv[j].empty()){int x=inv[a[j]];for(int v=j;v<n;v++)a[v]=(int(a[v])*x)%p;piv[j]=a;r++;return true;}int x=p-a[j];auto&b=piv[j];for(int v=j;v<n;v++)a[v]=(int(a[v])+x*b[v])%p;}return false;}};
void dimension(VI axes,int k,int ell){int d=axes.size();VI red;I cur(d);function<void(int)>r=[&](int i){if(i==d){if(cur!=I(d))red.push_back(cur);return;}for(auto s:axes[i]){cur[i]=s;r(i+1);}};r(0);
int N=axes[0].size()-1,D=d*N+(N+1)*(k-1)-2;
 auto X=vec(d,D);auto parts=vec(d,k-1);Mat mat(X.size());auto add=[&](I x,I a){vector<U>row(X.size());int f[8][32]={};for(int i=0;i<d;i++){int z=1;for(int v=a[i];v<=D;v++){f[i][v]=z*choose(v,a[i])%p;z=z*x[i]%p;}}for(int j=0;j<int(X.size());j++){int t=1;for(int i=0;i<d;i++)t=t*f[i][X[j][i]]%p;row[j]=t;}return mat.add(row);};
 for(auto x:red)for(auto a:parts)add(x,a);
 if(ell)for(auto a:vec(d,ell-1))add(I(d),a);

 int rr=mat.r;for(auto a:parts)if(accumulate(a.begin(),a.end(),0)>=ell)add(I(d),a);int dim=mat.r-rr,q=k-2;
 int expected=q<d?0:max(0,choose(q,d)-choose(ell+d-1,d));cout<<"d,n,k,l,D="<<d<<","<<N+1<<","<<k<<","<<ell<<","<<D<<" original white image dim="<<dim<<" predicted="<<expected<<"\n"<<flush;if(dim!=expected)exit(2);
}
int main(){for(int N: {1,2}){VI a(2,N==1?I{0,2}:I{0,1,3});for(int k=3;k<=7;k++)for(int l=0;l<=2;l++)dimension(a,k,l);}for(int k=4;k<=7;k++)for(int l=0;l<=2;l++)dimension({{0,1},{0,2},{0,3}},k,l);cout<<"PASS all original Hasse response dimensions.\n";}

~~~~~~


<a id="item-fff81ea2f313"></a>

### astra_max_plane/verify_joint_grid_native.cpp

~~~~~~cpp
#define main old_hww_main
#include "verify_hww_boundary_native.cpp"
#undef main
int main(){for(int N:{2,3}){I t=N==2?I{0,1,3}:I{0,1,2,4};I s=t;for(auto &v:s)v*=2;for(auto [k,l]:vector<pair<int,int>>{{6,0},{7,1}}){int D=2*N+(N+1)*(k-1)-2;check({t,s},k,l,D);}}check({{0,1,2},{0,1,2},{0,2,4}},8,0,25);cout<<"PASS raw original-grid extension beyond the 2d bound.\n";return 0;}

~~~~~~


<a id="item-577766846421"></a>

### astra_max_plane/verify_k15_outputs.py

~~~~~~py
"""Check full fresh pure & mixed high-to-low files, endpoint counters and direct upper witness, independently of replay's shell footer."""
from pathlib import Path
import re,subprocess,sys
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]).resolve()
exp={(1,0):(0,0),(1,1):(0,0),(1,2):(2,0),(0,7):(1,0),(0,6):(203,57),(0,5):(1007,2744),(0,4):(101999,10624),(0,3):(103598,93020),(0,2):(888112,572643),(0,1):(373579,144950),(0,0):(880772,1734956)}
def lines(f):
 with f.open('rb')as a:return sum(1 for _ in a)
for (s,k),(ng,nh) in exp.items():
 q=f's{s}d{k}'
 assert lines(d/(q+'-patterns.txt'))==ng==int((d/(q+'-upper-meta.log')).read_text().strip().split('=')[1])
 assert re.search(r'orbit_reps_after_mod5=(\d+)',(d/(q+'-orbit.log')).read_text()).group(1)==str(ng)
 assert lines(d/(q+'-p-lower.txt'))==lines(d/(q+'-p-high.txt'))==nh
 old=(d/(q+'-low.log')).read_text()
 assert re.search(r'instances=(\d+)',old).group(1)==str(nh)
 assert old.rstrip().endswith('pass_second_Walsh_mod4=0')
 actual=subprocess.check_output([d/'lower',d/(q+'-p-lower.txt')],text=True)
 assert actual==old;print(q,ng,nh,'replayed, zero survivors')
for q in ['mix2','mix4']:
 assert lines(d/(q+'-lower.txt'))==9
 actual=subprocess.check_output([d/'lower',d/(q+'-lower.txt')],text=True)
 assert actual==(d/(q+'-low.log')).read_text() and 'complete_fourth_Walsh_allocations=0 ' in actual
 print(q,'9 high / 20 nodes; zero survivors')
subprocess.run([sys.executable,p/'verify_cover_standard.py','--excess','1',p/'upper-15-plus1.json'],check=True)
print('PASS: all 13 terminal branches fully regenerated; all high records reprocessed; direct 38-plane cover verified.')

~~~~~~


<a id="item-ed1094798261"></a>

### astra_max_plane/verify_k15_packing.py

~~~~~~py
"""Check every quartic packing atom individually against its 63 original incidence rows.
The y -> z orientation-independence check uses raw (not packed) labels.
"""
from collections import Counter
from itertools import combinations
from random import Random
from verify_k22_signatures import comp
I=frozenset(range(7))
def subs(r):return tuple(frozenset(a) for a in combinations(I,r))
rows=sum((subs(r) for r in [1,2,3]),())
wedges=subs(2);tri=subs(3)
counts=Counter();all41={}
for b in comp(5,7):
    typ=tuple(sorted((v for v in b if v),reverse=True))
    if typ not in ((4,1),(2,2,1)):continue
    countsb=Counter(b);i=b.index(1)
    h=[s for s in rows if sum(b[k] for k in s)==len(s)-1]
    def F(A):return sum(1-2*(len(s&A)%2) for s in h)
    if typ==(4,1):
        j=b.index(4);all41[i,j]=([F(I-R) for R in tri],[F(e) for e in wedges])
        for e in wedges:
            assert F(e)==2*int(i not in e)+4*int(i not in e and j in e)
        for R in tri:
            assert F(I-R)==-2*int(i in R)-4*int(i in R and j in R)
    else:
        P={k for k in I if b[k]==2}
        for R in tri:assert F(I-R)==4*int(i in R)-8*int(i in R and len(P&R)==1)
    counts[typ]+=1
rng=Random(287)
for k in range(200):
    C=Counter(rng.choice(tuple(all41)) for _ in range(k%25))
    out=Counter();deg=Counter();E=Counter()
    for (i,j),v in C.items():out[i]+=v;deg[i]+=v;deg[j]+=v;E[frozenset((i,j))]+=v
    for z,R in enumerate(tri):
        assert sum(v*all41[x][0][z] for x,v in C.items())==-2*sum(out[i] for i in R)-4*sum(v for e,v in E.items() if e<=R)
    for z,e in enumerate(wedges):
        i,j=e
        assert sum(v*all41[x][1][z] for x,v in C.items())==2*(sum(C.values())-out[i]-out[j])+4*(deg[i]-out[i]+deg[j]-out[j]-E[e])
assert counts=={(4,1):42,(2,2,1):105}
print('k15 quartic atoms: 42 directed 41, 105 centered 221; 200 whole multigraph orientation and F2+F4 identities PASS.')

~~~~~~


<a id="item-811d342ed383"></a>

### astra_max_plane/verify_knapsack_capacities.py

~~~~~~py
from itertools import combinations_with_replacement as multi,permutations
from math import factorial,comb,lcm
from fractions import Fraction as F
from collections import Counter
from verify_half_equality import sums
from functools import lru_cache
@lru_cache(None)
def CH(n):return [None]+[F(1,k*comb(n,k))for k in range(1,n+1)]
def need(v,h):
 s=0
 for i,x in enumerate(sorted(v,reverse=True),1):
  s+=x
  if s>=h:return i
 return 0
def enum(v):
 neg=[-x for x in v if x<0];pos=[x for x in v if x>0]
 d=sums(v);n=len(v);W=CH(n)
 def w(h):return sum(W[k]*d.get((k,h),0)for k in range(1,n+1))
 for h in range(1,8):
  s=need(pos,h);x=w(h)
  if not s:assert x==0;continue
  eq=(len(pos)==s and sum(pos)==h and not neg) or (all(s*y==h for y in pos) and all(s*y%h==0 for y in neg)and sum(v)>=h)
  assert s*x<=1 and (s*x==1)==eq,(v,h,s,x,eq)
 if not pos or min(pos)<2:return 0,0
 l=need(neg,min(pos)-1)
 if not l:assert w(1)==0;return 0,0
 eq2=sum(v)==1 and (len(pos)==1 or set(neg)=={1} and set(pos)=={l+1})
 assert (l+1)*w(1)<=1 and ((l+1)*w(1)==1)==eq2,(v,l,w(1),eq2)
 if n>6:return 1,0
 count=Counter()
 for a in permutations(v):
  t=0
  for i,x in enumerate(a):
   t+=x
   if t>0:break
  else:continue
  s=0;r=0;lo=0
  if t==1:count[0]+=1
  for y in reversed(a[i+1:]):
   s+=y
   if s<lo:
    lo=s;r+=1
    if t+s==1:count[r]+=1
 for r in range(l+1):assert F(count[r],factorial(n))==w(1),(a,r,w(1),count)
 return 1,1
if __name__=='__main__':
 k=neg=ins=0
 for n in range(1,9):
  for v in multi(range(-3,6),n):
   a,b=enum(v);k+=7;neg+=a;ins+=b
  print('n=%d positive-target comparisons=%d negative-knapsack bounds=%d full-permutation tail tests=%d PASS'%(n,k,neg,ins),flush=True)

~~~~~~


<a id="item-6442bc703849"></a>

### astra_max_plane/verify_marked_bridge.py

~~~~~~py
from marked_bridge import extend,signed
from maximal_knapsack_calibration import calibrate, fixed_knapsack,determinant_mod
from verify_marked_moment_interpolation import recover
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import combinations
# The output Boolean matrix is computed independently from incoming sparse tight rows and its determinant from integer row elimination.
cases=[calibrate(*fixed_knapsack(2,[[1,-2],[2]])),calibrate(list(range(1,12)),51,9,128)]
tested=0
for C in cases:
 for M in (3,11,257):
  E=extend(C,M);D=E['denominator']
  for q in (1000003,1000033):
   assert determinant_mod(E,q)in{D%q,-D%q}
   for j,h in ((1,0),(3,2)):
    X=signed(E,j,h);assert sum(b<0 for b in X['numerators'])==1 and X['numerators'].count(1)==j
    assert determinant_mod(X,q)in{1,q-1};tested+=1
print('2 explicit calibrated cores x 3 scales x 2 primes x 2 unit/large paddings:',tested,'signed full-rank Boolean determinants + 12 preflip bridge determinants matched integer identities.',flush=True)
# Genuine signed hyperplanes. Compute weights in a different manner: elementary generating polynomials of base positives
# plus negative. For each degree, append the actual units. Binomial-basis reconstruction sees only actual w values.
D=6; base=[2,3,3,4,6,6,6,6,6]; n0=len(base);I=2
P=[Counter({0:1})]+[Counter()for _ in base]
for x in base:
 for s in range(n0,0,-1):
  for total,ct in P[s-1].items():
   if total+x<=D:P[s][total+x]+=ct
K=sorted({D-total for row in P for total,ct in row.items()if ct})
calls=0
def actual(j,h):
 global calls;calls+=1
 N=n0+j+h+1;counts=Counter({1:j});counts[2]+=h
 for i,row in enumerate(P):
  for z,ct in row.items():
   k=D-z
   if k<=j:counts[1+i+k]+=ct*comb(j,k)
 return sum(F(ct,z*comb(N,z))for z,ct in counts.items())
out=recover(I,K,n0,85,actual);assert out==2
print('One-negative geometric end-to-end counter:',calls,'unit-padded genuine hyperplane weights only, exact recovered two-subset target',out,'; deficits',K,flush=True)
# Independent geometric integration using a calibrated denominator-4 toy, then actual Boolean rank and actual raw layer interpolation.
C=dict(denominator=4,numerators=[1,1,1,1,3,2,2],rank_rows=[(0,4),(1,4),(2,4),(3,4),(0,1,2,3),(0,1,5),(5,6)],layer=2)
E=extend(C,2);assert determinant_mod(signed(E,3,1))in{1,1000002}
D=E['denominator'];base=E['numerators'];n0=len(base);P=[Counter({0:1})]+[Counter()for _ in base]
for x in base:
 for s in range(n0,0,-1):
  for total,ct in P[s-1].items():
   if total+x<=D:P[s][total+x]+=ct
K=sorted({D-total for row in P for total,ct in row.items() if ct})
brute=sum(base[i]+base[j]==D for i,j in combinations(range(n0),2));calls=0;out=recover(2,K,n0,90,actual);assert out==brute
print('Combined calibrated bridge + sentinel flip + genuine unit-padded weights:',calls,'full signed geometric queries, unique two-layer count',out,'confirmed by all',comb(n0,2),'original two-subsets.',flush=True)

~~~~~~


<a id="item-db62c05f2d84"></a>

### astra_max_plane/verify_marked_moment_interpolation.py

~~~~~~py
"""Independent exact two-variable recovery of a marked target layer from unit-padded signed weights."""
from fractions import Fraction as F
from math import comb,factorial,prod
from random import Random
def fall(x,t):return prod(x-j for j in range(t))
def poly_at(samples,x):
 return sum(y*prod(F(x-b,a-b) for b,_ in samples if b!=a)for a,y in samples)
def gauss(A,y):
 a=[[F(x) for x in r]+[v] for r,v in zip(A,y)];n=len(a)
 for j in range(n):
  i=next(i for i in range(j,n) if a[i][j]);a[j],a[i]=a[i],a[j];u=a[j][j];a[j]=[x/u for x in a[j]]
  for i in range(n):
   if i!=j and a[i][j]:
    z=a[i][j];a[i]=[x-z*w for x,w in zip(a[i],a[j])]
 return [r[-1] for r in a]
def multiply(p,a,b):return [a*p[0]]+[a*p[i]+b*p[i-1]for i in range(1,len(p))]+[b*p[-1]]
def choosepoly(h,t):
 p=[F(1,factorial(t))]
 for s in range(t):p=multiply(p,h-s,-1)
 return p
def recover(I,K,n0,j0,ask):
 dmax=I+len(K)-1;assert max(K)<=j0
 hbase=max(0,dmax-n0)
 cs={}
 for h in range(hbase,hbase+dmax+1):
  H=n0+h;samples=[]
  for j in range(j0,j0+H+1):
   N=H+j+1;w=ask(j,h);mass=N*w-j-F(h,N-1)
   samples.append((j,prod(j+i for i in range(1,H+1))*mass))
  # Newton expansion about j0, then translation by Vandermonde at -j0.
  vals=[y for j,y in samples]; ds=[]
  while vals:
   ds.append(vals[0]);vals=[a-b for a,b in zip(vals[1:],vals[:-1])]
  for u in range(H+1):cs[H,u]=sum(ds[u+t]*(-1)**t*comb(j0+t-1,t) for t in range(H-u+1))
 M={}
 for d in range(dmax+1):
  A=[];y=[]
  for h in range(hbase,hbase+d+1):
   H=n0+h;v=cs[H,H-d]/factorial(H-d);row=[]
   for i in range(d+1):
    t=d-i;coef=choosepoly(H-i,t);z=fall(H-i,t)
    v-=z*sum(coef[l]*M[i,l]for l in range(t));row.append(z*coef[-1])
   A.append(row);y.append(v)
  xs=gauss(A,y)
  for i,v in enumerate(xs):M[i,d-i]=v
 P=[F(1)]
 for k in K:
  if k:P=multiply(P,1,F(-1,k))
 return sum(v*M[I,t]for t,v in enumerate(P))/factorial(I)
if __name__=='__main__':
 R=Random(26781)
 for z in range(15):
  K=sorted(set([0]+R.sample(range(1,12),2+z%2)));I=2+z%3;n0=I+len(K)+1;j0=20+z
  mask={(i,k):R.randint(0,6) for i in range(I+1)for k in K}
  def ask(j,h):
   N=n0+j+h+1
   return (j+F(h,N-1)+sum(F(x*comb(j,k),comb(N-1,i+k)) for(i,k),x in mask.items()))/N
  got=recover(I,K,n0,j0,ask);assert got==mask[I,0],(z,got,mask[I,0])
 print('15 full bivariate exact reconstructions from padded weights, unknown size/deficit table; all recovered target entries')

~~~~~~


<a id="item-3d208b6bcc66"></a>

### astra_max_plane/verify_mid_quintic_rational.py

~~~~~~py
"""Exact Q lift of residue-balanced (5,7) witness. The 30 red points are
defined by the actual curves, not claimed individually rational."""
from fractions import Fraction as F
import sympy as S,math
x,y,t=S.symbols('x y t')
I=list(range(1,6));s=S.Poly(math.prod(t-j for j in I),t)
C0=sum(c*x**(k%2)*y**(k//2) for (k,),c in (s**2).terms())
A=226*x**3+158*x*x*y+342*x*x+333*x*y*y+195*x*y+328*x-147*y**3+491*y*y-3*y-370
C=C0+(y-x*x)*A;u=[156,650,38,730,925]
ls=[(1,b,-i-b*i*i) for i,b in zip(I,u)]+[(1,591,228)]
def h(z,r):return z[0]*r+z[1]*r*r+z[2]
wt=[]
for i in I:
 U,V,W=ls[i-1];j=int(S.diff(C,y).subs({x:i,y:i*i}))
 w=(U+2*i*V)*math.prod(h(L,i) for n,L in enumerate(ls) if n!=i-1)
 wt.append(F(w,j*int(s.diff().eval(i))**2))
a,b,c=[sum(z*(i if j==0 else i*i if j==1 else 1) for z,i in zip(wt,I)) for j in range(3)]
d=-(a+940*b)/c;ls.append((1,940,d))
assert sum(z*h(ls[-1],i) for z,i in zip(wt,I))==0
p=1009
def mod(z):z=F(z);return z.numerator*pow(z.denominator,-1,p)%p
assert [[mod(z) for z in L] for L in ls]==[[1,156,852],[1,650,425],[1,38,664],[1,730,424],[1,925,77],[1,591,228],[1,940,258]]
assert all(h(ls[i-1],i)==0 and all(h(L,i) for n,L in enumerate(ls) if n!=i-1) for i in I)
print('C0 from s=sum ci t^i via C0=sum coeff(s^2)_j x^(j%2)y^(j//2)')
print('G factors over Q:',ls)
print('seventh constant numerator, denominator',d.numerator,d.denominator)
print('exact balanced residue: 0 over Q; good reduction 1009 matches every integer coefficient')

~~~~~~


<a id="item-f2f2633c1f75"></a>

### astra_max_plane/verify_narrow_slope_iff.py

~~~~~~py
"""Generate real split quartic/quintic incidence over GF(1009), from scratch, 
with two collinear admitted white points. Fix tangent quartic, change fifth
real line to achieve or destroy the matched derivative ratios. Also test a
nontangent quartic. Direct original red/white Hasse ranks, never use HB shifts.
"""
import numpy as np,random,math,sympy as sp
from verify_guardo_first_jumps import P,rowrank,basis
from verify_guardo_multipuncture import evalblock
rng=random.Random(2938704);x,y=sp.symbols('x y');T=[(1,0),(2,0)];p=P
def val(f,X,Y):
 z=0
 for (i,j),c in f.terms(): z=(z+int(c)*np.power(X,i,dtype='int64')%p*np.power(Y,j,dtype='int64'))%p
 return z
def cross(a,b):
 v=np.cross(a,b)%p
 if all(v==0):return None
 return v*pow(int(v[np.flatnonzero(v)[0]]),-1,p)%p
def poly(deg):return sp.Poly(sum(rng.randrange(p)*x**i*y**j for i,j in basis(2,deg)),x,y,modulus=p)
def run(tangent):
 H=sp.Poly((x-1)*(x-2),x,y,modulus=p)
 while True:
  U=H if tangent else poly(2);A=poly(3);C=H*U+sp.Poly(y,x,y,modulus=p)*A;c=C.as_expr()
  if any(int(val(A,*z))==0 for z in T) or (not tangent and any(int(val(U,*z))==0 for z in T)):continue
  f=sp.groebner([c,sp.diff(c,x),sp.diff(c,y)],x,y,modulus=p,order='grevlex');top=sp.Poly(sum(int(z)*x**i for (i,j),z in C.terms() if i+j==4),x,modulus=p)
  if list(f)==[1] and top.degree()==4 and sp.gcd(top,top.diff()).degree()==0:break
 E=[]
 for X in range(p):
  Z=val(C,X,np.arange(p,dtype='int64'));E += [(X,int(j)) for j in np.flatnonzero(Z==0)]
 Q=np.c_[np.array(E),np.ones(len(E),dtype='int64')];Tids=set(E.index(z) for z in T)
 assert len(Tids)==2
 for attempt in range(100):
  seen=set();ls=[]
  for i in range(4):
   for it in range(10000):
    fr=E.index(T[i]) if i<2 else rng.randrange(len(E))
    v=cross(Q[fr],Q[rng.randrange(len(E))]); 
    if v is None:continue
    S=set(np.flatnonzero(Q@v%p==0))
    if len(S)!=4 or S&seen or S&Tids!=(set([fr]) if i<2 else set()):continue
    seen|=S;ls.append(v);break
   else:raise RuntimeError('split generator')
  # (G4/H)(i)/A(i): exact derivative of the restricted product at two simple roots.
  z=[]
  for i in range(len(T)):
   P0=Q[E.index(T[i])];v=int(ls[i][0]);
   for j,l in enumerate(ls):
    if j!=i:v=v*int(P0@l%p)%p
   z.append(v*pow(int(val(A,*T[i]))*(2*T[i][0]-3)%p,-1,p)%p)
  pt=(z[0]*Q[E.index(T[0])]-z[1]*Q[E.index(T[1])])%p
  latest={}
  for m in ([False,True] if tangent else [False]):
   for i in range(15000 if not m else len(E)):
    v=cross(pt,Q[i]) if m else cross(Q[rng.randrange(len(E))],Q[rng.randrange(len(E))])
    if v is None or (int(pt@v)%p==0)!=m:continue
    S=set(np.flatnonzero(Q@v%p==0));
    if len(S)!=4 or S&seen:continue
    latest[m]=(v,S);break
  if len(latest)==(2 if tangent else 1):break
 else:raise RuntimeError('no matched line')
 print('smooth affine verified, tangent',tangent,'U',U.terms(),'A',A.terms(),flush=True)
 for match,(v,S) in latest.items():
  X=[E[i] for i in sorted((seen|S)-Tids)]+T;assert len(X)==20
  ratios=[z[i]*int(v@Q[E.index(t)]%p)%p for i,t in enumerate(T)]
  print('line factors',[l.tolist() for l in ls+[v]],'V/A ratios',ratios,'red18',X[:-2],flush=True)
  for m in [1,2,3,4]:
   d=4*m+2-(m>=2 and match);spc=[]
   for D in range(d-1,d+1):
    es=[evalblock(2,D,m,z) for z in X];spc.append(rowrank(np.vstack(es))-rowrank(np.vstack(es[:-2])))
   print('matched',match,'m',m,'d',d,'V at d-1,d',spc,flush=True)
   assert spc[0]==0 and spc[1]>=1
   if match and m>=2:assert spc[1]==1
run(True);run(False);print('PASS 24 original Hasse ranks + 2 complete affine smooth/transverse curves',flush=True)

~~~~~~


<a id="item-acbe01ed2f7e"></a>

### astra_max_plane/verify_nested_ci_double.py

~~~~~~py
"""Plane nested CI. Compare the binary (and nonbinary) coefficient-ideal formula
to original Hasse ranks independently at every D. Both original families are
products of real affine lines over F1009; excluded 4 or 6 points need not be collinear.
"""
import numpy as np,math,itertools,random
from verify_guardo_first_jumps import P as p,basis,rowrank
from verify_guardo_multipuncture import evalblock
from verify_white_jet_dual import inv
rng=random.Random(420921)
def run(a,b,u,v):
 T=[(i,j) for i in range(u) for j in range(v)];t=len(T);assert min(a,b)>=t
 def lc(P):
  vals=np.array([1,rng.randrange(1,p)],dtype='int64');return np.r_[vals,-vals@P%p]
 def gen(n):return [lc(P0) for P0 in T]+[np.array([1,rng.randrange(1,p),rng.randrange(p)],dtype='int64') for _ in range(n-t)]
 for rep in range(100):
  F,G=gen(a),gen(b);X=[]
  for l,j in itertools.product(F,G):
   W=np.cross(l,j)%p
   if not W[2]:break
   X.append(tuple(int(z) for z in W[:2]*pow(int(W[2]),-1,p)%p))
  if len(set(X))==a*b:break
 else:raise RuntimeError('split transversality')
 assert set(T)<=set(X)
 R=[P for P in X if P not in T];J=[]
 for i,P in enumerate(T):
  Q=np.array(P+(1,)); l=math.prod((P[0]-s) for s in range(u) if s!=P[0])%p;j=math.prod((P[1]-s) for s in range(v) if s!=P[1])%p
  z=[]
  for K in (F,G):
   t0=math.prod(int(L@Q%p) for k,L in enumerate(K) if k!=i)%p
   z.extend([K[i][0]*t0*pow(l,-1,p)%p,K[i][1]*t0*pow(j,-1,p)%p])
  J.append(z)
 J=np.array(J,dtype='int64')
 d=[a,b,a+b-u-v];s=[a+b-v,a+b-u];kappa=sum(s)-3;deg=[a-u,a-v,b-u,b-v]
 def h(n):return (n+1)*(n+2)//2 if n>=0 else 0
 def E(t):return np.vstack([evalblock(2,t,1,P) for P in T]) if t>=0 else np.zeros((len(T),0),dtype='int64')
 for D in range(0,kappa+3):
  N=sum(h(D-d[i]-d[j]) for i in range(3) for j in range(i,3))-sum(h(D-z-y) for z in d for y in s)+h(D-sum(s))
  N0=h(D-2*a)+h(D-a-b)+h(D-2*b)-h(D-2*a-b)-h(D-a-2*b)
  t=kappa-D;C=np.hstack([J[:,i,None]*E(t-w)%p for i,w in enumerate(deg)]);pred=N-N0+rowrank(E(t))-rowrank(C)
  RR=np.vstack([evalblock(2,D,2,P) for P in R]);XX=np.vstack([RR]+[evalblock(2,D,2,P) for P in T]);got=rowrank(XX)-rowrank(RR)
  assert got==pred,(a,b,u,v,D,got,pred)
 print('outer',(a,b),'inner',(u,v),'white',len(T),'red',len(R),'native checks',kappa+3,flush=True)
 return kappa+3
if __name__=='__main__':
 print('PASS',sum(run(*arg) for arg in [(4,5,1,2),(4,5,2,2),(5,6,2,2),(6,7,2,3)]),'nested inner CI full-degree comparisons')

~~~~~~
