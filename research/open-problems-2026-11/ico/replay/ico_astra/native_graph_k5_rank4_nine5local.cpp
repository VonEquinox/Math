// Assign the physically labelled facets to real coordinate faces of a true 9-slot source section. Compare full membership partitions of all geometric raw circuit vertices against the true outer cone; deficits on any partition cell and forbidden genuine-zero pattern are final. Legitimate target reflection is not presumed. Incrementally sorting the labels on an identical *signed quotient ray* breaks only exact relabelling symmetries of the support relaxation.
#include<algorithm>
#include<vector>
#include<array>
#include<fstream>
#include<iostream>
#include<sstream>
#include<map>
#include<set>
#include<unordered_map>
#include<cassert>
#include<cstdint>
#include<string>
using namespace std;using U=uint64_t;using M=__uint128_t;int ct(U x){return __builtin_ctzll(x);}int sz(U x){return __builtin_popcountll(x);}struct Data{int m,n,t,k;vector<int>col,E,patt;int T[32]{},plane[32][32][32]{};M H[32]{};vector<array<int,4>>bad;};
Data A[2];struct Gr{unsigned p,s;M h;bool inj=false;};struct Face{unsigned s;int b;};struct Alg {Data*D;int cap,nodes,n,rank,z;vector<int>C,g;vector<Face>F;vector<unsigned>sub;int r[512]{};int comb[513]{};vector<pair<int,int>>equiv;array<int,25>ass; int caploc[125]{},danger[32][32][32]{};M span2[32]{};unordered_map<unsigned,unsigned char>rankcache;int numericdrops=0,capdrops=0;
 int prank(unsigned p){int a=sz(p);if(a<=3)return a;unsigned v=p;int k[3];for(int i=0;i<3;i++)k[i]=ct(v),v&=v-1;return (p&~D->plane[k[0]][k[1]][k[2]])?4:3;}
 int ub(unsigned s){auto it=rankcache.find(s);if(it!=rankcache.end())return it->second;unsigned t=s;int L=0;for(;s;s&=s-1)L|=C[ct(s)];int d=sz(L)-r[L];rankcache[t]=d;return d;}
 bool inj(int t,const Face&f){return prank(D->T[t])>=3&&ub(f.s)==3;}
 int loccap(M H){int s=0;while(H&&s<31){U lo=(U)H;int i=lo?ct(lo):64+ct(U(H>>64));s+=caploc[i];H^=M(1)<<i;}return s;}
 bool native(const Gr&e){if(!e.s)return !e.p;if(!e.h||sz(e.s)<sz(e.p)||prank(e.p)>ub(e.s))return 0;if(e.inj&&sz(e.s)>loccap(e.h)){capdrops++;return 0;}return 1;}
 bool valid(const Gr&g,int t,const Face&f){unsigned P=D->T[t],S=f.s;M H=D->H[t];bool st=inj(t,f);return native({g.p&P,g.s&S,g.h&H,g.inj||st})&&native({g.p&~P,g.s&~S,g.h&~H,g.inj});}
// Sharp real nonnegative zero closure, conditioned only on *all* remaining possible preimages of a target.
// For slot k every local balance of p holds if section-circuit quotient spans the k-th quotient vector.
// In a genuine positive signed relation, all-zero positive side <=> all-zero negative side.
// These constraints on the same physical column u_:k remain true when several p impose them jointly.
vector<array<unsigned,3>>rules; unsigned covers[9]{},spans[9]{};long long localdrop=0,localtrim=0;
unsigned closeZ(unsigned z,unsigned full){for(bool ch=true;ch;){unsigned old=z;for(auto u:rules)if(full&u[0]){if(!(u[1]&~z))z|=u[2];if(!(u[2]&~z))z|=u[1];}ch=old!=z;}return z;}
bool localFilter(unsigned*dom,unsigned used){
 unsigned aAll=(1u<<D->m)-1,Z0[9]{};for(unsigned m=used;m;m&=m-1){int f=ct(m);for(unsigned u=F[ass[f]].b;u;u&=u-1)Z0[ct(u)]|=1u<<f;}
 for(int it=0;it<4;it++){unsigned balanced[9]{},Z[9],Zp[32][9];copy(Z0,Z0+9,Z);
  for(int v=0;v<D->t;v++){
   unsigned q=dom[v];if(!q)return false;for(int k=0;k<9;k++){if(!(q&~spans[k]))balanced[k]|=1u<<v;if(!(q&~covers[k]))Z[k]|=D->col[D->E[v]];}
  }
  for(int k=0;k<9;k++){Z[k]=closeZ(Z[k],balanced[k]);if(Z[k]==aAll){localdrop++;return false;}for(int v=0;v<D->t;v++){unsigned s=D->col[D->E[v]];Zp[v][k]=closeZ(Z[k]|s,balanced[k]|(1u<<v));}}
  bool ch=false;for(int v=0;v<D->t;v++){unsigned bad0=0,Zv=D->col[D->E[v]],d0=dom[v];for(unsigned v0=d0;v0;v0&=v0-1){int c=ct(v0);unsigned mask=aAll;bool impossible=false;for(unsigned u=C[c];u;u&=u-1){int k=ct(u);mask&=Zp[v][k];if(Zp[v][k]==aAll){impossible=true;break;}}if(impossible||(mask&~Zv))bad0|=1u<<c;}if(bad0){ch=true;dom[v]&=~bad0;localtrim+=sz(bad0);if(!dom[v]){localdrop++;return false;}}}
  if(!ch)break;
 }return true;}

 bool nums(vector<Gr>&G,unsigned used){
   int owner[32][9]={},forced[32][9]={};unsigned dom[32]={};
   for(unsigned v=used;v;v&=v-1){int f=ct(v),B=F[ass[f]].b;for(int i=0;i<n;i++){unsigned k=C[i]&~B;if(sz(k)==1)owner[i][ct(k)]|=1<<f;}}
   for(auto&e:G)for(unsigned t=e.p;t;t&=t-1){int p=ct(t);dom[p]=e.s;for(int k=0;k<9;k++){unsigned om=used;for(unsigned v=e.s;v&&om;v&=v-1)om&=owner[ct(v)][k];forced[p][k]=om;}}
   bool changed=1;for(int iter=0;iter<3&&changed;iter++){changed=0;for(int p=0;p<D->t;p++)for(unsigned v=dom[p];v;v&=v-1){int c=ct(v);bool nogood=0;
     for(int k=0;k<9&&!nogood;k++)if(owner[c][k])for(int z=0;z<D->t&&!nogood;z++)if(z!=p&&forced[z][k])for(unsigned f=owner[c][k];f&&!nogood;f&=f-1)if(danger[p][z][ct(f)]&forced[z][k])nogood=1;
     if(nogood){dom[p]^=1u<<c;changed=1;if(!dom[p])return false;}}
    if(changed)for(int p=0;p<D->t;p++)for(int k=0;k<9;k++){unsigned a=used;for(unsigned v=dom[p];v&&a;v&=v-1)a&=owner[ct(v)][k];forced[p][k]=a;}
   }
   if(!localFilter(dom,used))return false;
   int match[32];fill(match,match+32,-1);auto aug=[&](auto&&self,int j,unsigned&seen)->bool{for(unsigned v=dom[j]&~seen;v;v&=v-1){int t=ct(v);if(seen>>t&1)continue;seen|=1u<<t;if(match[t]<0||self(self,match[t],seen)){match[t]=j;return true;}}return false;};for(int p=0;p<D->t;p++){unsigned seen=0;if(!aug(aug,p,seen))return false;}return true;}
 bool forced(int t){return ass[t]!=-1;}
 int finish(vector<Gr>&G){ // All mandatory vertex face traces must exist. Nonextreme requirements on a physical edge remain feasible only if all positive coordinates are witnessed on that exact permitted face.
  for(int k=0;k<D->n;k++){int e=D->col[k];unsigned a=(1u<<n)-1;for(int f=0;f<D->m;f++)if(e>>f&1)a&=F[ass[f]].s;if(!a)return 0;for(int f=0;f<D->m;f++)if(!(e>>f&1)&&!(a&~F[ass[f]].s))return 0;}
  int own[32][32];for(auto &q:own)fill(q,q+32,0);
  // When there are multiple raw representatives, mark a truly private owner ONLY when it is identical for every possible real representative.
  for(auto&e:G)if(e.p){if(sz(e.p)!=1)return 2;int j=ct(e.p);for(int f=0;f<D->m;f++){if(D->T[f]>>j&1)continue;int u=0;bool good=true;for(unsigned t=e.s;t;t&=t-1){int w=C[ct(t)]&~F[ass[f]].b;if(sz(w)!=1||(u&&u!=w)){good=false;break;}u=w;}if(good)own[f][j]=u;}}
  for(auto[f,j,g,k]:D->bad)if(own[f][j]&&own[f][j]==own[g][k])return 0;return 1;}
 int rec(vector<Gr>&G,unsigned used,vector<pair<int,int>>sym){if(++nodes>cap)return 2;if(sz(used)>=4&&!nums(G,used)){numericdrops++;return 0;}if(sz(used)==D->m)return finish(G);int best=-1;vector<int>xx;for(int t=0;t<D->m;t++)if(!(used>>t&1)){vector<int>v;for(int j=0;j<(int)F.size();j++){auto &f=F[j];bool ok=1;for(auto[a,b]:sym)if((!(f.b>>a&1))&&(f.b>>b&1)){ok=false;break;}if(!ok)continue;for(auto&c:G)if(!valid(c,t,f)){ok=false;break;}if(ok)v.push_back(j);if(best>=0&&v.size()>=xx.size())break;}if(!v.size())return 0;if(best<0||v.size()<xx.size())xx=move(v),best=t;}
   for(int f:xx){auto &X=F[f];vector<Gr>gg;for(auto&g:G){Gr a={g.p&D->T[best],g.s&X.s,g.h&D->H[best],g.inj||inj(best,X)},b={g.p&~D->T[best],g.s&~X.s,g.h&~D->H[best],g.inj};if(a.s)gg.push_back(a);if(b.s)gg.push_back(b);}auto sy=sym;sy.erase(remove_if(sy.begin(),sy.end(),[&](auto p){return ((X.b>>p.first)^(X.b>>p.second))&1;}),sy.end());ass[best]=f;int k=rec(gg,used|1u<<best,move(sy));ass[best]=-1;if(k)return k;}return 0;}
 int solve(){if(n<D->t)return 0;
 for(auto[f,j,p,k]:D->bad){danger[j][k][f]|=1<<p;danger[k][j][p]|=1<<f;}
 vector<int>vertex;set<int>req;for(int i:D->E)req.insert(D->col[i]);for(int a:D->patt){bool vm=true;for(int b:D->patt)if(a!=b&&!(a&~b)){vm=false;break;}if(vm)vertex.push_back(a);}
 for(int i=0;i<D->k;i++){int vc=0,ob=0;for(int j:vertex)if(!(D->patt[i]&~j))vc++,ob+=req.count(j);caploc[i]=vc==1?1:vc==2?2-ob:vc==ob?0:31;}for(int m=0;m<512;m++){int l=-3;bool tw=0;for(int i=0;i<9;i++)if((m>>i&1)&&g[i]>=0){if(l!=-3&&l!=g[i]/2)tw=1;l=g[i]/2;}r[m]=l==-3?0:tw?2:1;}for(int k=0;k<9;k++)for(int i=0;i<n;i++){if(C[i]>>k&1)covers[k]|=1u<<i;if(r[C[i]|(1<<k)]==r[C[i]])spans[k]|=1u<<i;}map<unsigned,int>ff;for(int m=0;m<512;m++){unsigned raw=0;int l=0;for(int j=0;j<n;j++)if(!(C[j]&~m))raw|=1u<<j,l|=C[j];ff[raw]=l;}for(auto[a,b]:ff)F.push_back({a,b});for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)if(g[i]==g[j])equiv.emplace_back(i,j);fill(ass.begin(),ass.end(),-1);vector<Gr>G{{(1u<<D->t)-1,(1u<<n)-1,((M(1)<<D->k)-1)}};return rec(G,0,equiv);}
};
int main(int ac,char**av){assert(ac==9);ifstream fk(av[8]);vector<array<unsigned,3>>rules[2];for(auto &rs:rules){int m;fk>>m;while(m--){array<unsigned,3>v;for(auto&i:v)fk>>i;rs.push_back(v);}}assert(fk);ifstream geom(av[1]),src(av[2]);ofstream out(av[3]);int side=atoi(av[4]),sh=atoi(av[5]),mod=atoi(av[6]),cap=atoi(av[7]);for(auto&D:A){geom>>D.m>>D.n>>D.t>>D.k;assert(D.k<128);for(int i=0,x;i<D.n;i++)geom>>x,D.col.push_back(x);for(int i=0,x;i<D.t;i++)geom>>x,D.E.push_back(x);for(int i=0,x;i<D.k;i++)geom>>x,D.patt.push_back(x);for(int t=0;t<D.m;t++){for(int p=0;p<D.t;p++)if(D.col[D.E[p]]>>t&1)D.T[t]|=1<<p;for(int p=0;p<D.k;p++)if(D.patt[p]>>t&1)D.H[t]|=M(1)<<p;}for(int a=0;a<D.t;a++)for(int b=a+1;b<D.t;b++)for(int c=b+1;c<D.t;c++){int x,y,z,m;geom>>x>>y>>z>>m;assert(x==a&&b==y&&c==z);D.plane[a][b][c]=m;}int n;geom>>n;while(n--){array<int,4>v;for(int&i:v)geom>>i;D.bad.push_back(v);}}string l;long long nn=0;int cnt[3]={};while(getline(src,l)){istringstream z(l);int id,r,m,h,n;string mu;z>>id>>r>>m>>h>>mu>>n;if(id%mod!=sh)continue;Alg t;t.rules=rules[side];t.D=&A[side];t.n=n;t.rank=r;t.z=h;t.cap=cap;t.nodes=0;t.g.assign(h,-1);for(int j=0;j<2*m;j++)for(int k=0;k<mu[j]-'a';k++)t.g.push_back(j);assert(t.g.size()==9);for(int j=0,x;j<n;j++)z>>x,t.C.push_back(x);int p=t.solve();cnt[p]++;nn+=t.nodes;out<<id<<" "<<p<<" "<<n<<" "<<t.nodes<<" "<<t.numericdrops<<" "<<t.capdrops<<" "<<t.localdrop<<" "<<t.localtrim<<endl;}cout<<"PASS folded nine native geometry side "<<side<<" shard "<<sh<<"/"<<mod<<" proved/relaxation/OPEN "<<cnt[0]<<" "<<cnt[1]<<" "<<cnt[2]<<" explored nodes "<<nn<<endl;}
