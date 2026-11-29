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
Bv fixedA{};int fixedB=1,budget=0,extraK=15;
W fixedW{};vector<int> fixedG;
void initfixed(){
 fixedG.clear();for(int g=0;g<(int)pm.size();g++){bool ok=true;for(int i=0;i<7;i++)if(fixedA[i]!=fixedA[permutations7[g][i]])ok=false;if(ok)fixedG.push_back(g);}
 fixedW={};for(int s:split){int w=0;for(int i=0;i<7;i++)if(s>>i&1)w+=fixedA[i];if(w!=fixedB)continue;
  for(int h=0;h<64;h++)fixedW[h]+=pop(s&walsh[h])%2?-1:1;
 }
}
bool budgetok(const R& p){
 int Six[7],cap=0;for(int i=0;i<7;i++){int t=127^(1<<i);int h=-targetK-fixedW[wid[t]];for(int j:p)h+=(pop(split[j]&t)&1)?-1:1;Six[i]=h;cap-=h;}
 if(cap<0)return false;
 for(int residue=0;residue<10;residue++){int sum=0;bool works=true;for(int i=0;i<7;++i){
   int x=((residue-Six[i])%10+10)%10;if(x%2){works=false;break;}sum+=x/2;}if(works&&30*sum<=cap)return true;}
 return false;
}
// Alternate exhaustive defect generation: grow the list one row at a time,
// canonicalizing within fixed-plane stabilizer; do not use top-budget filter.
vector<pair<R,int>> reduced(){
 vector<pair<R,int>> ret;for(int d=0;2*d<=budget;d++){int q=budget-2*d;set<R> now={{}};
  for(int j=0;j<d+q;j++){set<R> next;for(auto&p:now)for(int sm:(j<d?edge:tr)){R t=p;t.push_back(sr[sm]);sort(t.begin(),t.end());
    R best,im;for(int g:fixedG){im.clear();for(int i:t)im.push_back(sr[pm[g][split[i]]]);sort(im.begin(),im.end());if(best.empty()||im<best)best=im;}next.insert(best);}
    now.swap(next);}
  for(auto&p:now)ret.push_back({p,0});
 }return ret;
}
struct Cases{
 int id;R p;W wtar{};vector<int> Gid;Bv nd,ones,ones221,n5;vector<int> sel32;
 set<vector<int>> finalset;set<vector<int>> preseen;array<int,35> ds;array<int,21> dp;
 ll raw=0,seenSwitch=0,passed=0;ofstream& flow;ofstream& colout;
 Cases(int i,const R& prof,ofstream&f,ofstream&fcol):id(i),p(prof),flow(f),colout(fcol){
  for(int h=0;h<64;h++){int t=walsh[h];wtar[h]=(h? -targetK:63*targetK)-fixedW[h];for(int i:p)wtar[h]+=(pop(t&split[i])%2?-1:1);}
  for(int g:fixedG){R v;for(int i:p)v.push_back(sr[pm[g][split[i]]]);sort(v.begin(),v.end());if(v==p)Gid.push_back(g);}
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
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];
  // Congruence differences independent of #32; early purely generic restriction.
  int req=-1;for(int i=0;i<7;i++){int z=(-2*n5[i]-wtar[wid[127^(1<<i)]])%10;if(z<0)z+=10;if(i&&z!=req)return;req=z;}
  for(int c=0;30*nm+35*c<=cap;c++){
   if((cap-30*nm-35*c)%10!=0)continue;try32(c,0,cs);
  }
 }
 void run(){
  int d=0;for(int j:p)d+=(pop(split[j])==2);int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];for(int m=0;30*m<=cap;m++)visit5(0,m);
  int ix=0;for(auto cs:finalset){const W a=fwcols(cs);
   flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';
   colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;
  }cout<<id<<" switch="<<seenSwitch<<" raw="<<raw<<" feasible-quota="<<passed<<" high-orbits="<<ix<<endl;
 }
};
int main(int ac,char**av){if(ac!=4)return 2;init();targetK=atoi(av[1]);string pre=av[3];ifstream fi(av[2]);int counter=0,plane=0;ofstream f(pre+"-lower.txt"),hi(pre+"-high.txt"),pat(pre+"-patterns.txt");
 while(fi>>budget>>fixedB){for(int&x:fixedA)fi>>x;if(budget<0||budget>9)return 3;initfixed();auto profiles=reduced();
 cout<<"fixed_plane "<<plane<<" fixed_group="<<fixedG.size()<<" excess_budget="<<budget<<" allowed_profiles="<<profiles.size()<<endl;
 for(auto&rec:profiles){pat<<counter<<" "<<plane;for(int j:rec.first)pat<<" "<<split[j];pat<<"\n";Cases cs(counter,rec.first,f,hi);cs.run();counter++;}plane++;f.flush();hi.flush();pat.flush();}
}
