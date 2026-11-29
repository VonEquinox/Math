// Full pure-double branch: 53 forced S2xS5 excess buckets; A-orientation split; store all labelled one side, enumerate one S5 representative of a single opposite bucket (no symmetry of the sought cover assumed).
#define main previous_mitm_main
#include "pair_lattice_mitm.cpp"
#undef main
namespace pp{
using D=array<unsigned char,10>;using G=array<int,5>;using Q7=array<int,7>;using U=uint64_t;int nh,bin[11][10],sz[11],mult[11],edge[10][2];S marks[11][10],target,offset;
U C[48][48],ord[11][27];vector<G>pes;vector<D>ep;map<pair<int,int>,vector<uint32_t>>canon;struct Item{S s;uint32_t rank;};map<pair<int,int>,vector<Item>>rawcache,cncache;
U combos(int k,int n){return C[k+n-1][n];}
D decode(int k,int n,U h){D d{};for(int j=0;j<k-1;j++){for(int t=0;t<=n;t++){U c=combos(k-1-j,n-t);if(h<c){d[j]=t;n-=t;break;}h-=c;}}d[k-1]=n;assert(h==0);return d;}
void read(istream&f,S&s){f>>s.x>>s.y>>s.z>>s.f>>s.g;}
S value(int i,const D&d){S s{};for(int j=0;j<sz[i];j++)for(int t=0;t<d[j];t++)s=add(s,marks[i][j]);return s;}
void init(){for(int i=0;i<48;i++){C[i][0]=C[i][i]=1;for(int j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}
 int e=0,id[5][5]{};for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){edge[e][0]=i;edge[e][1]=j;id[i][j]=id[j][i]=e++;}
 G p={0,1,2,3,4};do{pes.push_back(p);D E{};for(int i=0;i<10;i++)E[i]=id[p[edge[i][0]]][p[edge[i][1]]];ep.push_back(E);
 for(int k:{1,5,10}){bool seen[10]{};U z[27]{};z[0]=1;for(int j=0;j<k;j++)if(!seen[j]){int L=0;for(int x=j;!seen[x];x=k==1?0:k==5?p[x]:E[x])seen[x]=1,L++;for(int n=L;n<27;n++)z[n]+=z[n-L];}for(int n=0;n<27;n++)ord[k][n]+=z[n];}}while(next_permutation(p.begin(),p.end()));for(int k:{1,5,10})for(int n=0;n<27;n++){assert(ord[k][n]%120==0);ord[k][n]/=120;}}
bool canonical(int k,D const&d){if(k==1)return true;if(k==5)return is_sorted(d.begin(),d.begin()+5);G degree{};for(int j=0;j<10;j++)degree[edge[j][0]]+=d[j],degree[edge[j][1]]+=d[j];if(!is_sorted(degree.begin(),degree.end()))return false;
 for(int g=1;g<120;g++){auto&p=pes[g];bool ok=1;for(int i=0;i<5;i++)if(degree[i]!=degree[p[i]]){ok=0;break;}if(!ok)continue;auto&m=ep[g];for(int i=0;i<10;i++)if(d[m[i]]!=d[i]){if(d[m[i]]<d[i])return false;break;}}return true;}
template<class F>void all(int k,int n,F cb){D d{};U h=0;auto fn=[&](auto&&self,int i,int z)->void{if(i==k-1){d[i]=z;cb(d,h++);return;}for(int t=0;t<=z;t++){d[i]=t;self(self,i+1,z-t);}};fn(fn,0,n);assert(h==combos(k,n));}
vector<uint32_t>const& getcan(int k,int n){auto id=make_pair(k,n);if(!canon.count(id)){auto&z=canon[id];z.reserve(ord[k][n]);all(k,n,[&](D const&v,U h){if(canonical(k,v))z.push_back(h);});assert(z.size()==ord[k][n]);}return canon.at(id);}
template<class F>void options(int i,bool c,F cb){int k=sz[i],n=mult[i];auto id=make_pair(i,n);if(c){if(!cncache.count(id)){auto&zs=cncache[id];for(auto h:getcan(k,n)){auto d=decode(k,n,h);zs.push_back({value(i,d),h});}}for(auto&j:cncache.at(id))cb(j);return;}
 if(combos(k,n)<=150000){if(!rawcache.count(id)){auto&z=rawcache[id];z.reserve(combos(k,n));all(k,n,[&](D const&d,U h){z.push_back({value(i,d),uint32_t(h)});});}for(auto&e:rawcache.at(id))cb(e);}
 else all(k,n,[&](D const&d,U h){cb(Item{value(i,d),uint32_t(h)});});}
vector<pair<U,uint32_t>>tmp;uint32_t picks[11]{};U curr,npos,basevis,searchvis,subjobs;int prof;ofstream o;bool nocanon=false;double maxcost;
void emit(vector<int>const&left,U g){for(auto j=left.rbegin();j!=left.rend();j++){U n=combos(sz[*j],mult[*j]);picks[*j]=g%n;g/=n;}assert(!g);o<<prof<<" E";for(int i=0;i<11;i++){D d=decode(sz[i],mult[i],picks[i]);for(int j=0;j<sz[i];j++)for(int k=0;k<d[j];k++)o<<' '<<bin[i][j];}o<<'\n';npos++;}
void process(){vector<int>L,R,active;offset={};U alln=1;for(int j=0;j<11;j++){picks[j]=0;if(combos(sz[j],mult[j])==1){offset=add(offset,value(j,decode(sz[j],mult[j],0)));continue;}active.push_back(j);U n=combos(sz[j],mult[j]);assert(ULLONG_MAX/n>=alln);alln*=n;}
 double best=1e100;int canonid=-1;U szl=0,szr=0;for(int m=0;m<(1<<active.size());m++){U x=1;double gain=1;int maxc=-1;for(int i=0;i<int(active.size());i++){int g=active[i];U t=combos(sz[g],mult[g]);if(m>>i&1)x*=t;else{double v=double(t)/ord[sz[g]][mult[g]];if(v>gain){gain=v;maxc=g;}}}if(x>4500000)continue;if(nocanon)maxc=-1,gain=1;double y=double(alln/x)/gain,score=x*2+y;if(score>=best)continue;best=score;szl=x;szr=llround(y);L.clear();R.clear();canonid=maxc;for(int i=0;i<int(active.size());i++)(m>>i&1?L:R).push_back(active[i]);}
 assert(best<1e100&&szl<=UINT32_MAX);maxcost=max(maxcost,best);tmp.clear();tmp.reserve(szl);basevis+=szl;searchvis+=szr;subjobs++;
 auto left=[&](auto&&self,int j,S s)->void{if(j==int(L.size())){tmp.emplace_back(key(s),uint32_t(tmp.size()));return;}int g=L[j];options(g,false,[&](Item const&e){self(self,j+1,add(s,e.s));});};left(left,0,S{});assert(tmp.size()==szl);sort(tmp.begin(),tmp.end());auto goal=add(target,neg(offset));if(canonid>=0){auto q=find(R.begin(),R.end(),canonid);assert(q!=R.end());iter_swap(R.begin(),q);}
 U visits=0;auto right=[&](auto&&self,int j,S s)->void{if(j==int(R.size())){visits++;auto q=key(add(goal,neg(s)));auto i=lower_bound(tmp.begin(),tmp.end(),make_pair(q,uint32_t(0)));while(i!=tmp.end()&&i->first==q){emit(L,i->second);i++;}return;}int g=R[j];options(g,g==canonid,[&](Item const&e){picks[g]=e.rank;self(self,j+1,add(s,e.s));});};right(right,0,S{});assert(visits==szr);}
}
int main(int ac,char**av){using namespace pp;assert(ac==5||ac==6);int low=atoi(av[3]),high=atoi(av[4]);if(ac==6)nocanon=true;init();ifstream f(av[1]);read(f,target);f>>nh;assert(nh>=1&&nh<=5);mult[10]=nh;o.open(av[2]);for(int j=0;j<11;j++){f>>sz[j];for(int i=0;i<sz[j];i++){f>>bin[j][i];read(f,marks[j][i]);}}int n;f>>n;
 for(int h=0;h<n;h++){Q7 e;for(int&z:e)f>>z;if(h<low||h>=high)continue;assert(e[0]==e[3]&&e[1]==e[2]+nh);prof=h;npos=basevis=searchvis=subjobs=0;maxcost=0;for(int i=0;i<4;i++)mult[i]=e[i];for(int c=0;c<=e[4];c++)for(int d=0;d<=e[5];d++)for(int t=0;t<=e[6];t++){std::array<int,3>x={c,d,t},y={e[4]-c,e[5]-d,e[6]-t};if(x>y&&!nocanon)continue;mult[4]=c;mult[5]=y[0];mult[6]=d;mult[7]=y[1];mult[8]=t;mult[9]=y[2];process();}cout<<"profile "<<prof<<" positive objects";for(int z:e)cout<<' '<<z;cout<<" pointed tasks "<<subjobs<<" stored "<<basevis<<" probed "<<searchvis<<" lattice survivors "<<npos<<endl;}return 0;}
