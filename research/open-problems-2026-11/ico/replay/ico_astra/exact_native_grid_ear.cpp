// Complete matching bound with exactly one credited triple column, other credited columns distinct native pairs. Two repeated row-pair types fix a tree of true slope ratios at the triple; one repeated type leaves an unconstrained positive parameter, and taking it large tests every attainable pair simultaneously. Integer Q(phi), no floating arithmetic.
#include<bits/stdc++.h>
using namespace std;using J=__int128;using L=long long;using U=unsigned;struct K{L a,b,c;bool operator<(K v)const{return tie(a,b,c)<tie(v.a,v.b,v.c);}};
K reg(J a,J b,J c){const J M=J(1)<<56;assert(c!=0&&a<M&&a>-M&&b<M&&b>-M&&c<M&&c>-M);L x=a,y=b,z=c,g=gcd(gcd(abs(x),abs(y)),abs(z));if(z<0)g=-g;return{x/g,y/g,z/g};}K operator+(K u,K v){return reg(J(u.a)*v.c+J(v.a)*u.c,J(u.b)*v.c+J(v.b)*u.c,J(u.c)*v.c);}K operator-(K u,K v){v.a=-v.a;v.b=-v.b;return u+v;}K operator*(K u,K v){return reg(J(u.a)*v.a+J(u.b)*v.b,J(u.a)*v.b+J(u.b)*v.a+J(u.b)*v.b,J(u.c)*v.c);}K operator/(K u,K v){return u*K{(v.a+v.b)*v.c,-v.b*v.c,v.a*v.a+v.a*v.b-v.b*v.b};}int sg(K v){L x=2*v.a+v.b,y=v.b;if(!x||!y||(x>0)==(y>0))return (x?x:y)>0?1:(x?x:y)<0?-1:0;J d=J(x)*x-J(5)*y*y;return (d>0?1:-1)*(x>0?1:-1);}const K O{0,0,1},I{1,0,1};K input(){L a,b,c;cin>>a>>b>>c;return reg(a,b,c);}using V=array<K,4>;V N[30],F[32],Zero{O,O,O,O};
bool eq(K a,K b){return tie(a.a,a.b,a.c)==tie(b.a,b.b,b.c);}bool eq(V a,V b){for(int i=0;i<4;i++)if(!eq(a[i],b[i]))return false;return true;}
V plusv(V a,V b){for(int k=0;k<4;k++)a[k]=a[k]+b[k];return a;}V subv(V a,V b){for(int k=0;k<4;k++)a[k]=a[k]-b[k];return a;}V scale(K t,V a){for(K&x:a)x=t*x;return a;}
K dotv(V a,V b){K c=O;for(int k=0;k<4;k++)c=c+a[k]*b[k];return c;}
map<V,int> native;map<V,vector<V>>cache;map<K,map<pair<int,int>,K>> pairs[30][30];
bool inside(V a){if(sg(a[3])<=0)return false;for(V f:F)if(sg(dotv(a,f))<0)return false;return true;}
int label(V a){if(sg(a[3])<=0)return -1;auto it=native.find(scale(I/a[3],a));return it==native.end()?-1:it->second;}
pair<K,V> normal(V d){for(K x:d)if(sg(x)){if(sg(x)<0)x=O-x;return {x,scale(I/x,d)};}return {O,Zero};}
int cd[30][30];K invd[30][30];
const vector<V>& get(V n){auto[it,fresh]=cache.try_emplace(n);auto&L=it->second;if(!fresh||eq(n,Zero))return L;
 for(int i=0;i<30;i++)for(int j=0;j<30;j++)if(i!=j){int k=cd[i][j];K y=(n[k]-n[3]*N[i][k])*invd[i][j],x=y+n[3];if(sg(x)<=0||sg(y)<=0)continue;V z=scale(x,N[i]);if(eq(subv(z,scale(y,N[j])),n))L.push_back(z);}assert(L.size()<=1);return L;}
struct Node{map<pair<int,int>,int>edge;vector<int>id;};vector<Node>T(1);int ss;struct State{int n[2];V a[2][10];int M[2][10][10];U used=0;State(){n[0]=2;n[1]=ss;memset(M,-1,sizeof(M));}};ofstream out;vector<int>hits;long long nodes=0,lefts=0,tests=0;int maxYes;
void dfs(int v,State&S){nodes++;assert(nodes<200000000);for(int id:T[v].id){hits[id]++;lefts++;assert(lefts<=maxYes);out<<id<<" "<<S.n[0]<<" "<<S.n[1];for(int i=0;i<S.n[0];i++)for(int j=0;j<S.n[1];j++)out<<" "<<S.M[0][i][j];out<<"\n";}
 for(auto [s0,u]:T[v].edge){auto [s,m]=s0;if(s==2){
 int ma=m&1023,mb=m>>10,oi=-1,oj=-1;for(int i=0;i<S.n[0];i++)for(int j=0;j<S.n[1];j++)if((mb>>i&1)&&(ma>>j&1)&&S.M[0][i][j]>=0){oi=i;oj=j;}assert(oi>=0);int x=S.M[0][oi][oj];V cr=plusv(S.a[0][oi],S.a[1][oj]);K g=cr[3];assert(eq(cr,scale(g,N[x])));
 for(int y=0;y<30;y++)if(!(S.used>>y&1))for(auto&[t0,ls]:pairs[x][y])for(auto&[ab,be]:ls){auto[z,w0]=ab;U root=(1u<<y)|(1u<<z)|(1u<<w0);if(__builtin_popcount(root)!=3||(root&S.used))continue;tests++;
  V A=subv(scale(g*t0,N[y]),S.a[1][oj]),B=subv(scale(g*be,N[z]),S.a[0][oi]);assert(label(plusv(A,B))==w0);
  int nr=S.n[0],nc=S.n[1];U used=S.used|(1u<<w0);bool ok=true;int zz[2][10];
  for(int sh=0;sh<2&&ok;sh++)for(int j=0;j<S.n[1-sh];j++){V W=plusv(sh?B:A,S.a[1-sh][j]);if((sh?mb:ma)>>j&1){int lbl=label(W);if(lbl<0||(used>>lbl&1)){ok=false;break;}used|=1u<<lbl;zz[sh][j]=lbl;}else{if(!inside(W)){ok=false;break;}zz[sh][j]=-1;}}
  if(!ok)continue;U old=S.used;S.used=used;for(int j=0;j<nc;j++)S.M[0][nr][j]=S.M[1][j][nr]=zz[0][j];for(int i=0;i<nr;i++)S.M[0][i][nc]=S.M[1][nc][i]=zz[1][i];S.M[0][nr][nc]=S.M[1][nc][nr]=w0;S.a[0][S.n[0]++]=A;S.a[1][S.n[1]++]=B;dfs(u,S);S.n[0]--;S.n[1]--;S.used=old;
 }continue;
}
int t=1-s;int i0=-1;K gain;const vector<V>*best=nullptr;for(int i=0;i<S.n[t];i++)if(m>>i&1)for(int j=0;j<i;j++)if(m>>j&1){auto[g,n]=normal(subv(S.a[t][i],S.a[t][j]));const auto&c=get(n);if(!best||c.size()<best->size()){best=&c;i0=i;gain=g;}}assert(best&&i0>=0);
  for(V z:*best){tests++;V w=subv(scale(gain,z),S.a[t][i0]);int k=S.n[s];U used=S.used;bool ok=true;int b[10];for(int j=0;j<S.n[t];j++){V c=plusv(w,S.a[t][j]);if(m>>j&1){int id=label(c);if(id<0||(used>>id&1)){ok=false;break;}used|=1u<<id;b[j]=id;}else{if(!inside(c)){ok=false;break;}b[j]=-1;}}
   if(ok){U old=S.used;S.used=used;for(int j=0;j<S.n[t];j++)S.M[s][k][j]=S.M[t][j][k]=b[j];S.a[s][S.n[s]++]=w;dfs(u,S);S.n[s]--;S.used=old;}
  }}
}
int main(int ac,char**av){assert(ac==8);ifstream aux(av[1]),geom(av[2]),se(av[3]),pg(av[4]);out.open(av[5]);ss=atoi(av[6]);maxYes=atoi(av[7]);assert(ss==3||ss==4);long long c,d;for(auto&r:N)for(K&z:r){geom>>c>>d;z=reg(c,d,1);}for(auto&r:F)for(K&z:r){geom>>c>>d;z=reg(c,d,1);}assert(geom);for(int i=0;i<30;i++){native[N[i]]=i;for(int j=0;j<30;j++)if(i!=j){int k=0;while(k<3&&eq(N[i][k],N[j][k]))k++;assert(k<3);cd[i][j]=k;invd[i][j]=I/(N[i][k]-N[j][k]);}}
 auto kread=[&](){L a,b,c;aux>>a>>b>>c;return reg(a,b,c);};for(int i=0;i<32*30;i++)kread();int nr;aux>>nr;for(int q=0;q<nr;q++){int x,y,j;aux>>x>>y;K t=kread();aux>>j;V dif=subv(N[x],scale(t,N[y]));auto[g,n]=normal(dif);set<V> z;while(j--){int a,b;aux>>a>>b;K h=kread();pairs[x][y][t][{a,b}]=h;K f=h/g;z.insert(scale(f,N[a]));}
  auto it=cache.find(n);if(it==cache.end())cache[n]={z.begin(),z.end()};else{assert(it->second.size()==z.size());for(const auto&v:it->second)assert(z.count(v));}}
 assert(cache.size()==4474);
 int k,m,a,b;while(pg>>k>>a>>b>>m){assert(k==hits.size());hits.push_back(0);int i=0;while(m--){int side,mask;pg>>side>>mask;auto key=make_pair(side,mask);if(!T[i].edge.count(key)){int z=T.size();T[i].edge[key]=z;T.push_back({});}i=T[i].edge[key];}T[i].id.push_back(k);}
 for(int i=0;i<180;i++)se>>k;int roots;se>>roots;for(int h=0;h<roots;h++){State S;vector<pair<int,int>>r(ss);for(auto&[a,b]:r)se>>a>>b;auto[x,y]=r[0];int ok=0;for(auto&[t,dc]:pairs[x][y]){bool yes=true;for(auto a:r)if(!dc.count(a))yes=false;if(!yes)continue;ok++;S.a[0][0]=Zero;S.a[0][1]=subv(scale(t,N[y]),N[x]);for(int j=0;j<ss;j++){auto[a,b]=r[j];S.a[1][j]=scale(dc[r[j]],N[a]);assert(label(plusv(S.a[0][1],S.a[1][j]))==b);S.M[0][0][j]=S.M[1][j][0]=a;S.M[0][1][j]=S.M[1][j][1]=b;S.used|=(1u<<a)|(1u<<b);}assert(__builtin_popcount(S.used)==2*ss);dfs(0,S);}assert(ok==1);if(h%400==0)cerr<<"exact native anchor "<<h<<" nodes "<<nodes<<" checks "<<tests<<" real partial/full hits "<<lefts<<" cached true differences "<<cache.size()<<endl;}
 assert(se);int pos=count_if(hits.begin(),hits.end(),[](int n){return n>0;});cout<<"PASS DIRECT REAL Q(phi) native exact trie: "<<roots<<" roots, "<<hits.size()<<" graph charts, "<<T.size()<<" distinct closure prefixes, "<<nodes<<" real propagation nodes, "<<tests<<" actual chord candidates tested with every physical crossing, "<<lefts<<" real partly or fully placed marked grids in "<<pos<<" graph types. No modular reduction or numeric tolerance.\n";
}
