// Exact one-dimensional integer spectra. Every profile group has a fixed number
// of columns; the excess on each layer also has an exactly known total. No LP.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}
constexpr int NN=2048;using B=bitset<NN>;vector<U>AS,vs;U lay[4]={};struct Ym{array<U,3> b{};array<int,3>a{};vector<int> coeff;};
vector<Ym>F;vector<array<vector<int>,4>> ehit;
inline int val(const Ym&y,U x){int p=0;for(int j=0;j<3;j++)if(y.a[j])p+=y.a[j]*pc(y.b[j]&x);return p;}
void add(array<U,3>b,array<int,3>a){Ym y{b,a,{}};for(int i=0;i<63;i++)y.coeff.push_back(val(y,1ull<<i));if(*max_element(y.coeff.begin(),y.coeff.end())==0)return;F.push_back(y);array<vector<int>,4>dd;
 for(int l=1;l<=3;l++){for(int i=0;i<63;i++)if(lay[l]>>i&1)dd[l].push_back(y.coeff[i]);sort(dd[l].begin(),dd[l].end());dd[l].erase(unique(dd[l].begin(),dd[l].end()),dd[l].end());}ehit.push_back(dd);}
void make(){for(int x=1;x<128;x++)if(pc(x)<=3){lay[pc(x)]|=1ull<<vs.size();vs.push_back(x);}
 for(int T=1;T<128;T++)if(pc(T)%2==0){U odd=0;for(int i=0;i<63;i++)if(pc(vs[i]&T)&1)odd|=1ull<<i;
  for(int s:{7,1,2,4,3,5,6}){U l=0;for(int i=1;i<=3;i++)if(s>>(i-1)&1)l|=lay[i];add({odd&l,0,0},{1,0,0});}}
 for(int e=1;e<128;e++)if(pc(e)==2){array<U,3>Q={};for(int i=0;i<63;i++){int c=pc(vs[i]&e);if(c==1)continue;int r=pc(vs[i])-(c==2);r=min(r,6-r);assert(r>=1&&r<=3);Q[r-1]|=1ull<<i;}
  for(array<int,3>co:{array<int,3>{9,6,4},array<int,3>{12,3,2},array<int,3>{1,1,1},array<int,3>{3,2,1},array<int,3>{1,0,0},array<int,3>{0,1,0},array<int,3>{0,0,1}})add(Q,co);}
 // All affine F2-flat fibers for up to three parity coordinates, not
 // assumed Euclidean slices: used only as honest 0/1 test weights on the 63 points.
 int cutdim=getenv("CUBE_MOMENT_DIM")?atoi(getenv("CUBE_MOMENT_DIM")):2;
 vector<U> W(64);for(int a=0;a<64;a++)for(int j=0;j<63;j++){int x=vs[j];if(x&64)x^=127;if(pc(x&a)&1)W[a]|=1ull<<j;}
 const U FULL=(1ull<<63)-1;set<U> ff;
 for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)if((a^b)>b){
  for(int u=0;u<2;u++)for(int v=0;v<2;v++)ff.insert((u?W[a]:~W[a])&(v?W[b]:~W[b])&FULL);
  if(cutdim>=3)for(int c=b+1;c<64;c++){if(c==(a^b))continue;array<int,7>z={a,b,a^b,c,a^c,b^c,a^b^c};sort(z.begin(),z.end());int x0=z[0],x1=z[1],x2=0;for(int v:z)if(v!=x0&&v!=x1&&v!=(x0^x1)){x2=v;break;}if(a!=x0||b!=x1||c!=x2)continue;
   for(int u=0;u<2;u++)for(int v=0;v<2;v++)for(int t=0;t<2;t++)ff.insert((u?W[a]:~W[a])&(v?W[b]:~W[b])&(t?W[c]:~W[c])&FULL);}
 }
 for(U x:ff)add({x,0,0},{1,0,0});
}
struct Cas{int g,o;vector<int>t,n;vector<vector<int>>cols;};
vector<vector<short>>tab;
B power(B cur,const vector<int>&diff,int n){if(n==0||(diff.size()==1&&diff[0]==0))return cur;while(n--){B z;for(int a:diff)z|=cur<<a;cur=z;}return cur;}
bool prune(Cas&c,const vector<int>&d,vector<int>&sp, bool filter=true){
 const int G=c.n.size();int E[4]={};for(int l=1;l<=3;l++){for(int i=0;i<63;i++)if(lay[l]>>i&1)E[l]-=d[i];
  for(int g=0;g<G;g++)E[l]+=c.n[g]*pc(AS[c.cols[g].front()]&lay[l]);if(E[l]<0)return false;}
 vector<B>targets(F.size());vector<int>tarBase(F.size());for(int q=0;q<(int)F.size();q++){
  int b=inner_product(d.begin(),d.end(),F[q].coeff.begin(),0);B T;T[0]=1;
  for(int l=1;l<=3;l++){auto w=ehit[q][l];int mn=w.front();b+=mn*E[l];for(auto&v:w)v-=mn;T=power(T,w,E[l]);}
  int mxE=0;for(int l=1;l<=3;l++)mxE+=E[l]*(ehit[q][l].back()-ehit[q][l].front());assert(mxE<NN);targets[q]=T;tarBase[q]=b;}
 for(int it=0;it<(filter?4:1);it++){bool changed=false;
 for(int q=0;q<(int)F.size();q++){array<vector<int>,16>opts;assert(G<16);array<int,16>mi;int base=0;
  for(int a=0;a<G;a++){array<char,192>seen{};for(int j:c.cols[a]){int v=tab[j][q];assert(v<192);seen[v]=1;}for(int b=0;b<192;b++)if(seen[b])opts[a].push_back(b);mi[a]=opts[a][0];base+=mi[a]*c.n[a];for(int&x:opts[a])x-=mi[a];}
  // All true raw totals and normalized variable spreads <2048 for this parameter.
  int ma=0;for(int a=0;a<G;a++)ma+=c.n[a]*opts[a].back();assert(ma<NN);B tt=tarBase[q]>=base?targets[q]<<(tarBase[q]-base):targets[q]>>(base-tarBase[q]);if(tt.none()){sp={q,it,0};return false;}
  B all;all[0]=1;for(int a=0;a<G;a++)all=power(all,opts[a],c.n[a]);if(!(all&tt).any()){sp={q,it,1};return false;}
  if(!filter)continue;
  for(int a=0;a<G;a++)if(opts[a].size()>1){B sub;sub[0]=1;for(int b=0;b<G;b++)sub=power(sub,opts[b],c.n[b]-(a==b));
   array<char,192>ok{};for(int z:opts[a])ok[z+mi[a]]=(bool)((sub<<z)&tt).any();auto&js=c.cols[a];auto n0=js.size();js.erase(remove_if(js.begin(),js.end(),[&](int j){return !ok[tab[j][q]];}),js.end());if(js.empty()){sp={q,it,2};return false;}if(js.size()!=n0)changed=true;
  }
 }if(!changed)break;}
 return true;
}
int main(int ac,char**av){string pre=av[1],input=av[2],out=av[3];int filter=ac>4?atoi(av[4]):1;ifstream ff(pre+".graphs");int id,gg,e,o,n;vector<vector<int>>D;
 while(ff>>id>>gg>>e>>o>>n){D.emplace_back(63);for(int&v:D.back())ff>>v;}
 {ifstream is("nonedge.bin",ios::binary);U z;while(is.read((char*)&z,8))AS.push_back(z);}make();
 vector<Cas> cs;set<int>used;ifstream is(input);while(is>>id>>o>>n){Cas x;x.g=id;x.o=o;x.cols.resize(n);for(int i=0;i<n;i++){int t,v,nj;is>>t>>v>>nj;x.t.push_back(t);x.n.push_back(v);x.cols[i].resize(nj);}for(auto&v:x.cols)for(int&j:v)is>>j,used.insert(j);cs.push_back(move(x));}
 tab.resize(AS.size());for(int j:used){auto&v=tab[j];v.reserve(F.size());for(auto&f:F)v.push_back(val(f,AS[j]));}
 ofstream fs(out);int cnt=0,yes=0;long long ncol=0;for(auto&c:cs){vector<int>r;if(prune(c,D[c.g],r,filter)){
  fs<<c.g<<" "<<c.o<<" "<<c.n.size();for(int g=0;g<(int)c.n.size();g++)fs<<" "<<c.t[g]<<" "<<c.n[g]<<" "<<c.cols[g].size();for(auto&v:c.cols)for(int j:v)fs<<" "<<j,ncol++;fs<<"\n";yes++;}cnt++;}
 cout<<"TOTAL "<<cnt<<" moment-admissible "<<yes<<" signatures "<<F.size()<<" cols "<<ncol<<endl;
}
