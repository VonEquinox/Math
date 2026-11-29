// Exact seven-row local-cover support filter. It only deletes proven-infeasible patterns;
// a bounded local search returns "possible" when unfinished. No full cover concluded from local checks.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}using D=array<int,7>;
struct Orb{int E;array<int,7>ind;U reach;};struct G{int graph;D dummy;vector<int>d;};
struct Group{int n,typ;vector<int>ids;};
int CAP=1300;long long nn=0;vector<U>A;vector<Orb>flat;vector<G>graphs;vector<vector<unsigned char>>projTab;int Nall=0;
struct Local{vector<vector<int>> pat;vector<int>ct;array<array<int,128>,12>mx;vector<vector<signed char>> wl;unordered_set<string>no;int nodes=0,maskall;D orig;
 int check(vector<int>n,D d){
  if(++nodes>CAP)return 1;int mask=0;for(int i=0;i<7;i++)if(d[i]>0)mask|=1<<i;if(!mask)return 1;
  string key;for(int v:n)key.push_back(char(v));for(int v:d)key.push_back(char(max(0,v)));if(no.count(key))return 0;
  int best=INT_MAX,B=mask;for(int u=mask;u;u=(u-1)&mask){int h=0;for(int i=0;i<7;i++)if(u>>i&1)h+=d[i];for(int g=0;g<(int)n.size();g++)h-=n[g]*mx[g][u];if(h>0){no.insert(key);return 0;}int tight=-h;if(tight<best){best=tight;B=u;}}
  int pos=-1,bestpat=1000;vector<int>choices;
  for(int g=0;g<(int)n.size();g++)if(n[g]){
   vector<int>opts;for(int p:pat[g])if(mx[g][B]-pc(p&B)<=best){int v=p&mask;bool keep=true;for(int r:opts)if((r&v)==v){keep=false;break;}if(keep){opts.erase(remove_if(opts.begin(),opts.end(),[&](int r){return (r&v)==r;}),opts.end());opts.push_back(v);}}
   if(opts.empty()){no.insert(key);return 0;}if((int)opts.size()<bestpat){bestpat=opts.size();choices=opts;pos=g;}
  }
  if(pos<0){no.insert(key);return 0;}n[pos]--;sort(choices.begin(),choices.end(),[&](int a,int b){int delta=0;for(int i=0;i<7;i++)delta+=d[i]*((a>>i&1)-(b>>i&1));return delta>0;});
  for(int p:choices){D e=d;for(int i=0;i<7;i++)if(p>>i&1)e[i]=max(0,e[i]-1);if(check(n,e))return 1;}no.insert(key);return 0;
 }
 Local(const vector<Group>&gr,const Orb&f,int F,D d){
  orig=d;for(auto&g:gr){array<bool,128>ok{};for(int x:g.ids)ok[projTab[x][F]]=true;vector<int>opts;for(int i=0;i<128;i++)if(ok[i]){bool keep=true;for(int j=i+1;j<128;j++)if(ok[j]&&(j&i)==i){keep=false;break;}if(keep)opts.push_back(i);}int h=pat.size();pat.push_back(opts);ct.push_back(g.n);wl.push_back(vector<signed char>(128,-1));mx[h]={};for(int u=0;u<128;u++)for(int x:opts)mx[h][u]=max(mx[h][u],pc(u&x));}
 }
 bool base(){nodes=0;return check(ct,orig);}
 bool can(int g,int p){int&unused=nodes;(void)unused;auto&v=wl[g][p];if(v>=0)return v;auto c=ct;c[g]--;auto d=orig;for(int i=0;i<7;i++)if(p>>i&1)d[i]=max(0,d[i]-1);nodes=0;return v=check(c,d);}
};
int main(int ac,char**av){if(ac<6)return 2;string dir=av[1];int top=atoi(av[4]);CAP=atoi(av[5]);U m;{ifstream s(dir+"/nonedge.bin",ios::binary);while(s.read((char*)&m,8))A.push_back(m);}
 {ifstream ff(dir+"/six10.parts");int e,c,b;while(ff>>e>>m>>c>>b){if(b!=4||pc(m)!=7)continue;Orb f{};f.E=e;f.reach=m;int j=0;for(auto v=m;v;v&=v-1)f.ind[j++]=__builtin_ctzll(v);flat.push_back(f);}}
 {ifstream ff(dir+"/six10.graphs");int i,g,E,o,n;while(ff>>i>>g>>E>>o>>n){G a;a.graph=g;a.d.resize(63);for(auto&v:a.d)ff>>v;graphs.push_back(a);}}
 string l;ifstream ii(av[2]);ofstream oo(av[3]);int all=0,kept=0,removed=0,before=0;projTab.resize(A.size());
 while(getline(ii,l)){stringstream si(l);int id,op,n;si>>id>>op>>n;vector<Group>gr(n);for(auto&g:gr){int k;si>>g.typ>>g.n>>k;g.ids.resize(k);}for(auto&g:gr)for(int&x:g.ids){si>>x;if(projTab[x].empty()){auto &P=projTab[x];P.resize(flat.size());for(int f=0;f<(int)P.size();f++){int t=0;for(int j=0;j<7;j++)if(A[x]>>flat[f].ind[j]&1)t|=1<<j;P[f]=t;}}}assert(si);int gmask=graphs[id].graph;auto &d=graphs[id].d;int nb=0;for(auto&g:gr)nb+=g.ids.size();
  vector<pair<int,int>>rank;for(int h=0;h<(int)flat.size();h++){auto &f=flat[h];int score=pc(gmask&f.E)*60;for(int j:f.ind)score+=d[j]*d[j];rank.push_back({-score,h});}sort(rank.begin(),rank.end());bool ok=true;
  for(int k=0;k<min(top,(int)rank.size());k++){int h=rank[k].second;D a;for(int j=0;j<7;j++)a[j]=d[flat[h].ind[j]];Local y(gr,flat[h],h,a);if(!y.base()){ok=false;break;}
   for(int t=0;t<n;t++){auto &v=gr[t].ids;v.erase(remove_if(v.begin(),v.end(),[&](int j){return !y.can(t,projTab[j][h]);}),v.end());if(v.empty()){ok=false;break;}}if(!ok)break;}
  if(ok){oo<<id<<' '<<op<<' '<<n;int na=0;for(auto&g:gr){oo<<' '<<g.typ<<' '<<g.n<<' '<<g.ids.size();na+=g.ids.size();}for(auto&g:gr)for(int j:g.ids)oo<<' '<<j;oo<<'\n';removed+=nb-na;kept++;}before+=nb;all++;}cout<<all<<" profiles; "<<kept<<" local survivors; columns removed in survivors "<<removed<<" of original total "<<before<<endl;}
