// Assign the physically labelled facets to real coordinate faces of a true 9-slot source section. Compare full membership partitions of all geometric raw circuit vertices against the true outer cone; deficits on any partition cell and forbidden genuine-zero pattern are final. Legitimate target reflection is not presumed. Incrementally sorting the labels on an identical *signed quotient ray* breaks only exact relabelling symmetries of the support relaxation.
#include<algorithm>
#include<vector>
#include<array>
#include<fstream>
#include<iostream>
#include<sstream>
#include<map>
#include<set>
#include<cassert>
#include<cstdint>
#include<string>
using namespace std;using U=uint64_t;using M=__uint128_t;int ct(U x){return __builtin_ctzll(x);}int sz(U x){return __builtin_popcountll(x);}struct Data{int m,n,t,k;vector<int>col,E,patt;int T[32]{},plane[32][32][32]{};M H[32]{};vector<array<int,4>>bad;};
Data A[2];struct Gr{unsigned p,s;M h;};struct Face{unsigned s;int b;};struct Alg {Data*D;int cap,nodes,n,rank,z;vector<int>C,g;vector<Face>F;vector<unsigned>sub;int r[512]{};int comb[513]{};vector<pair<int,int>>equiv;array<int,25>ass;
 int prank(unsigned p){int a=sz(p);if(a<=3)return a;unsigned v=p;int k[3];for(int i=0;i<3;i++)k[i]=ct(v),v&=v-1;return (p&~D->plane[k[0]][k[1]][k[2]])?4:3;}
 int ub(unsigned s){int L=0;for(;s;s&=s-1)L|=C[ct(s)];return sz(L)-r[L];}
 bool native(const Gr&e){return !e.s?(!e.p):e.h&&sz(e.s)>=sz(e.p)&&prank(e.p)<=ub(e.s);}
 bool valid(const Gr&g,int t,const Face&f){unsigned P=D->T[t],S=f.s;M H=D->H[t];if(ub(S)==3&&sz(S)!=sz(P))return false;
 for(int h=0;h<D->m;h++)if(ass[h]>=0){unsigned U=P&D->T[h],W=S&F[ass[h]].s;if(!U!=!W||sz(U)>sz(W))return false;if(U&&ub(W)==prank(U)&&sz(U)!=sz(W))return false;}
 return native({g.p&P,g.s&S,g.h&H})&&native({g.p&~P,g.s&~S,g.h&~H});}
 bool forced(int t){return ass[t]!=-1;}
 int finish(vector<Gr>&G){ // All mandatory vertex face traces must exist. Nonextreme requirements on a physical edge remain feasible only if all positive coordinates are witnessed on that exact permitted face.
  for(int k=0;k<D->n;k++){int e=D->col[k];unsigned a=(1u<<n)-1;for(int f=0;f<D->m;f++)if(e>>f&1)a&=F[ass[f]].s;if(!a)return 0;for(int f=0;f<D->m;f++)if(!(e>>f&1)&&!(a&~F[ass[f]].s))return 0;}
  int own[32][32];for(auto &q:own)fill(q,q+32,0);
  // When there are multiple raw representatives, mark a truly private owner ONLY when it is identical for every possible real representative.
  for(auto&e:G)if(e.p){if(sz(e.p)!=1)return 2;int j=ct(e.p);for(int f=0;f<D->m;f++){if(D->T[f]>>j&1)continue;int u=0;bool good=true;for(unsigned t=e.s;t;t&=t-1){int w=C[ct(t)]&~F[ass[f]].b;if(sz(w)!=1||(u&&u!=w)){good=false;break;}u=w;}if(good)own[f][j]=u;}}
  for(auto[f,j,g,k]:D->bad)if(own[f][j]&&own[f][j]==own[g][k])return 0;return 1;}
 int rec(vector<Gr>&G,unsigned used,vector<pair<int,int>>sym){if(++nodes>cap)return 2;if(sz(used)==D->m)return finish(G);int best=-1;vector<int>xx;for(int t=D->m-1;t>=0;t--)if(!(used>>t&1)){vector<int>v;for(int j=0;j<(int)F.size();j++){auto &f=F[j];bool ok=1;for(auto[a,b]:sym)if((!(f.b>>a&1))&&(f.b>>b&1)){ok=false;break;}if(!ok)continue;for(auto&c:G)if(!valid(c,t,f)){ok=false;break;}if(ok)v.push_back(j);if(best>=0&&v.size()>=xx.size())break;}if(!v.size())return 0;if(best<0||v.size()<xx.size())xx=move(v),best=t;}
   reverse(xx.begin(),xx.end());for(int f:xx){auto &X=F[f];vector<Gr>gg;for(auto&g:G){Gr a={g.p&D->T[best],g.s&X.s,g.h&D->H[best]},b={g.p&~D->T[best],g.s&~X.s,g.h&~D->H[best]};if(a.s)gg.push_back(a);if(b.s)gg.push_back(b);}auto sy=sym;sy.erase(remove_if(sy.begin(),sy.end(),[&](auto p){return ((X.b>>p.first)^(X.b>>p.second))&1;}),sy.end());ass[best]=f;int k=rec(gg,used|1u<<best,move(sy));ass[best]=-1;if(k)return k;}return 0;}
 int solve(){if(n<D->t)return 0;for(int m=0;m<512;m++){int l=-3;bool tw=0;for(int i=0;i<9;i++)if((m>>i&1)&&g[i]>=0){if(l!=-3&&l!=g[i]/2)tw=1;l=g[i]/2;}r[m]=l==-3?0:tw?2:1;}map<unsigned,int>ff;for(int m=0;m<512;m++){unsigned raw=0;int l=0;for(int j=0;j<n;j++)if(!(C[j]&~m))raw|=1u<<j,l|=C[j];ff[raw]=l;}for(auto[a,b]:ff)F.push_back({a,b});for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)if(g[i]==g[j])equiv.emplace_back(i,j);fill(ass.begin(),ass.end(),-1);vector<Gr>G{{(1u<<D->t)-1,(1u<<n)-1,((M(1)<<D->k)-1)}};return rec(G,0,equiv);}
};
int main(int ac,char**av){assert(ac==8);ifstream geom(av[1]),src(av[2]);ofstream out(av[3]);int side=atoi(av[4]),sh=atoi(av[5]),mod=atoi(av[6]),cap=atoi(av[7]);for(auto&D:A){geom>>D.m>>D.n>>D.t>>D.k;assert(D.k<128);for(int i=0,x;i<D.n;i++)geom>>x,D.col.push_back(x);for(int i=0,x;i<D.t;i++)geom>>x,D.E.push_back(x);for(int i=0,x;i<D.k;i++)geom>>x,D.patt.push_back(x);for(int t=0;t<D.m;t++){for(int p=0;p<D.t;p++)if(D.col[D.E[p]]>>t&1)D.T[t]|=1<<p;for(int p=0;p<D.k;p++)if(D.patt[p]>>t&1)D.H[t]|=M(1)<<p;}for(int a=0;a<D.t;a++)for(int b=a+1;b<D.t;b++)for(int c=b+1;c<D.t;c++){int x,y,z,m;geom>>x>>y>>z>>m;assert(x==a&&b==y&&c==z);D.plane[a][b][c]=m;}int n;geom>>n;while(n--){array<int,4>v;for(int&i:v)geom>>i;D.bad.push_back(v);}}string l;long long nn=0;int cnt[3]={};while(getline(src,l)){istringstream z(l);int id,r,m,h,n;string mu;z>>id>>r>>m>>h>>mu>>n;if(id%mod!=sh)continue;Alg t;t.D=&A[side];t.n=n;t.rank=r;t.z=h;t.cap=cap;t.nodes=0;t.g.assign(h,-1);for(int j=0;j<2*m;j++)for(int k=0;k<mu[j]-'a';k++)t.g.push_back(j);assert(t.g.size()==9);for(int j=0,x;j<n;j++)z>>x,t.C.push_back(x);int p=t.solve();cnt[p]++;nn+=t.nodes;out<<id<<" "<<p<<" "<<n<<" "<<t.nodes<<endl;}cout<<"PASS folded nine native geometry side "<<side<<" shard "<<sh<<"/"<<mod<<" proved/relaxation/OPEN "<<cnt[0]<<" "<<cnt[1]<<" "<<cnt[2]<<" explored nodes "<<nn<<endl;}
