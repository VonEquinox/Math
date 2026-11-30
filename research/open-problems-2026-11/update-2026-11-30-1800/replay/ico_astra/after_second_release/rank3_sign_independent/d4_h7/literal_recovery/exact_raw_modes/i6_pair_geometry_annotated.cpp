#include<bits/stdc++.h>
using namespace std;
using V=vector<int>;using P=array<int,2>;using S=array<int,4>;using W=array<int,6>;using B=uint64_t;
int sg(int x){return(x>0)-(x<0);}int pc(unsigned s){return __builtin_popcount(s);}
int det(P a,P b){return a[0]*b[1]-a[1]*b[0];}P neg(P x){return {-x[0],-x[1]};}
int id(S s){int k=0;for(int t:s)k=3*k+t+1;return k;}
const int D0=(1<<4)|(1<<10),D1=(1<<5)|(1<<9),DM=63;
const int Di[2]={D0,D1};
const array<int,6> F0=[](){array<int,6> a;for(int k=0;k<6;++k)a[k]=(1<<(6+k/3))|(1<<(8+k%3));return a;}();
bool apart(int w,int m){return (w&m)!=m;}
bool sr(int w){return pc(w)<=3&&apart(w,D0)&&apart(w,D1);}
struct Set {
 B a[12]{};
 bool any()const {B s=0;for(B x:a)s|=x;return s!=0;}
 void put(int n){a[n>>6]|=1ull<<(n&63);}
 Set operator&(const Set&r)const{Set t;for(int i=0;i<12;++i)t.a[i]=a[i]&r.a[i];return t;}
};
namespace canon6{
#include<bits/stdc++.h>
using namespace std;
using Mask=uint16_t;using W=vector<Mask>;using C=array<int,11>;using P=array<int,4>;
static const unsigned ALL=(1u<<11)-1;
int pc(unsigned a){return __builtin_popcount(a);}
C refine(const W&W0,C c){
 for(int rounds=0;rounds<11;++rounds){
  array<vector<uint64_t>,11> h;
  for(int f:W0){
   uint64_t a=0;array<int,11> u{};int n=0;
   for(unsigned g=f;g;g&=g-1)u[n++]=c[__builtin_ctz(g)]+1;
   sort(u.begin(),u.begin()+n);
   for(int j=0;j<n;++j)a=(a<<4)|u[j];
   for(unsigned g=f;g;g&=g-1)h[__builtin_ctz(g)].push_back(a);
  }
  array<int,11> p,o;
  for(int i=0;i<11;++i){sort(h[i].begin(),h[i].end());p[i]=i;}
  sort(p.begin(),p.end(),[&](int a,int b){return c[a]<c[b]||(c[a]==c[b]&&h[a]<h[b]);});
  int k=-1,pr=-1;
  for(int i:p){if(pr<0||c[pr]!=c[i]||h[pr]!=h[i])++k;o[i]=k;pr=i;}
  if(o==c)return o;
  c=o;
 }
 return c;
}
const vector<P> G{{0,1,2,3},{1,0,3,2}}; const P M{4,5,9,10}; const array<int,7> N{0,1,2,3,6,7,8};
pair<W,array<int,11>> canon(const W&W0){
 C c{0,0,0,0,2,2,1,1,1,3,3};c=refine(W0,c);
 P q{11,11,11,11};vector<P>J;
 for(auto&p:G){
  P t;for(int i=0;i<4;++i)t[i]=c[M[p[i]]];if(t<q){q=t;J.clear();}if(t==q)J.push_back(p);
 }
 W ans; array<int,11> best{};
 for(auto&m:J){
  C d=c;for(int i=0;i<4;++i)d[M[m[i]]]=11+i;d=refine(W0,d);
  array<int,7> p=N;
  sort(p.begin(),p.end(),[&](int a,int b){return pair(d[a],a)<pair(d[b],b);});
  vector<pair<int,int>> eq;
  for(int a=0,b=0;a<7;a=b){b=a+1;while(b<7&&d[p[a]]==d[p[b]])++b;if(b-a>1)eq.push_back({a,b});}
  auto dfs=[&](auto&&self,int j)->void{
   if(j<(int)eq.size()){
    auto[a,b]=eq[j];do self(self,j+1);while(next_permutation(p.begin()+a,p.begin()+b));return;
   }
   array<int,11>A;for(int i=0;i<7;++i)A[p[i]]=1<<N[i];for(int i=0;i<4;++i)A[M[m[i]]]=1<<M[i];
   W W1;W1.reserve(W0.size());for(unsigned v:W0){
    int w=0;for(unsigned b=v;b;b&=b-1)w|=A[__builtin_ctz(b)];W1.push_back(w);
   }
   sort(W1.begin(),W1.end());if(ans.empty()||W1<ans){ans=move(W1);best=A;}
  };dfs(dfs,0);
 }
 return {ans,best};
}
struct Hasher{
 size_t operator()(W const&w)const noexcept{uint64_t v=0xcbf29ce484222325ULL;for(unsigned z:w){v=(v^z)*0x100000001b3ULL;}return v;}
};

}

struct Collect{
 map<pair<V,V>,int> D;
 map<pair<V,V>,set<array<int,3>>> Meta;
 unordered_map<canon6::W,pair<canon6::W,array<int,11>>,canon6::Hasher> C;
 void insert(const V&A,const V&B,int ori){
  bool flip=A.size()>B.size()||(A.size()==B.size()&&A>B);
  const V&X=flip?B:A;const V&Y=flip?A:B;canon6::W w(X.begin(),X.end());auto f=C.find(w);
  if(f==C.end())f=C.emplace(w,canon6::canon(w)).first;
  const auto&[R,p]=f->second;V r(R.begin(),R.end()),y;
  for(int z:Y){int a=0;for(unsigned i=z;i;i&=i-1)a|=p[__builtin_ctz(i)];y.push_back(a);}
  sort(y.begin(),y.end());
  // The sole nontrivial grid switch permutes the two diagonals.
  bool ds=p[4]!=(1<<4);
  if(flip!=ds)swap(r,y);
  assert(all_of(r.begin(),r.end(),[](int v){return apart(v,D0);}));
  assert(all_of(y.begin(),y.end(),[](int v){return apart(v,D1);}));
  ++D[{r,y}];
  int u=p[0]|p[1], v=p[2]|p[3];
  if(ori&1)u=-u;if(ori&2)v=-v;
  if(abs(u)>abs(v))swap(u,v);
  Meta[{r,y}].insert({u,v,__builtin_ctz((unsigned)p[8])});
 }
 size_t size()const{return D.size();}
};

struct Chart {
 array<P,4>D;array<P,6> R;
 V pure,FM; vector<pair<int,int>> E;
 vector<S> state;array<int,81> at;
 vector<V> one,two;
 vector<array<array<vector<V>,17>,17>> paths;
 array<Set,4> Init;array<array<array<Set,3>,6>,4> Test;
 array<int,6>K{}; int od=0,wc0=0;long long nnode=0,finished=0,passed=0;int maxw=0;
 Collect&result;
 int orientation;
 S eval(P p)const{S r;for(int i=0;i<4;++i)r[i]=sg(det(D[i],p));return r;}
 bool star(const W&w,int j)const{
  for(int i=0;i<2;++i)for(int k=0;k<3;++k)if(!w[3*i+k]){
   int a=0,b=0,z=0;auto use=[&](int v){a+=v>0;b+=v<0;z+=!v;};
   for(P u:R)use(det(D[j],u));for(int k2=0;k2<2;++k2)use(-w[3*k2+k]);for(int i2=0;i2<3;++i2)use(-w[3*i+i2]);
   if(a<2||b<2||z>5)return false;
  }
  return true;
 }
 void scalar(int j){
  int a=sg(det(D[j],R[4])),b=-sg(det(D[j],R[5]));
  int rule=(!a?b:!b?a:a==b?a:0); // 0 means the two nonzero signed coefficients can oppose
  set<W>C;
  for(int v=0;v<3125;++v){
   array<int,5> p;int q=v;for(int&k:p){k=q%5;q/=5;}
   if(rule&&sg(p[4]-p[3])!=rule)continue;
   W w;for(int i=0;i<2;++i)for(int k=0;k<3;++k)w[3*i+k]=sg(p[k+2]-p[i]);
   if(w==W{}||!star(w,j))continue;
   C.insert(w);
  }
  int u=0;for(W w:C){Init[j].put(u);for(int i=0;i<6;++i)Test[j][i][w[i]+1].put(u);++u;}
  wc0+=u;
 }
 vector<V> edge(int a,int b,int I){
  S x=state[a],y=state[b];V G;set<V>Ans;
  for(int k=0;k<4;++k)if(x[k]*y[k]<0)G.push_back(k);
  const int n=G.size();int cap=1;for(int i=0;i<n;++i)cap*=n;
  for(int p=0;p<cap;++p){
   int u=p,m=0;S z;z.fill(-1);for(int j:G){z[j]=u%n;u/=n;m|=1<<z[j];}
   int L=pc(m);if(m!=(1<<L)-1)continue;
   V R0;bool ok=true;
   for(int t=0;t<=2*L;++t){
    S s;for(int j=0;j<4;++j){
     if(z[j]<0)s[j]=x[j]?x[j]:y[j];
     else s[j]=t==2*z[j]+1?0:(t<2*z[j]+1?x[j]:y[j]);
    }
    int ii=at[id(s)];if(ii<0){ok=false;break;}
    if(t%2)for(int v:one[ii])R0.push_back(v|I);
   }
   if(ok){sort(R0.begin(),R0.end());R0.erase(unique(R0.begin(),R0.end()),R0.end());Ans.insert(R0);}
  }
  return {Ans.begin(),Ans.end()};
 }
 Chart(P a,P b,int m,Collect&R0):D{P{1,0},P{0,1},a,b},result(R0),orientation(m){
  R={D[0],m&1?neg(D[0]):D[0],D[1],m&2?neg(D[1]):D[1],D[2],D[3]};
  for(int i=0;i<6;++i)for(int j=i+1;j<6;++j){
   int w=det(R[i],R[j]);if(!w&&(R[i][0]*R[j][0]+R[i][1]*R[j][1])<0)pure.push_back((1<<i)|(1<<j));
   for(int k=j+1;k<6;++k)if(w&&sg(w)==sg(det(R[j],R[k]))&&sg(w)==sg(det(R[k],R[i])))pure.push_back((1<<i)|(1<<j)|(1<<k));
  }
  V ij{0,1,2,3,4,5,6,7};vector<P>A;
  for(P q:D){A.push_back(q);A.push_back(neg(q));}
  auto high=[](P p){return p[1]>0||(p[1]==0&&p[0]>0);};
  sort(A.begin(),A.end(),[&](P a,P b){if(high(a)!=high(b))return high(a)>high(b);return det(a,b)>0;});
  vector<P> test{{0,0}};for(int i=0;i<8;++i){
   P a=A[i],b=A[(i+1)%8];assert(det(a,b)>0);test.push_back(a);test.push_back({a[0]+b[0],a[1]+b[1]});
  }
  at.fill(-1);
  for(P v:test){
   S s=eval(v);assert(at[id(s)]<0);at[id(s)]=state.size();state.push_back(s);
   V T,U;
   if(!v[0]&&!v[1]){T.push_back(0);U.push_back(0);}
   else for(int i=0;i<6;++i){
    if(!det(R[i],v)&&R[i][0]*v[0]+R[i][1]*v[1]>0){T.push_back(1<<i);U.push_back(1<<i);}
    for(int j=i+1;j<6;++j){int d=sg(det(R[i],R[j]));if(d&&sg(det(v,R[j]))==d&&sg(det(R[i],v))==d)U.push_back((1<<i)|(1<<j));}
   }
   one.push_back(T);two.push_back(U);
  }
  for(int i=0;i<6;++i)for(int j=i+1;j<6;++j)if(pc(F0[i]|F0[j])==3){
   E.push_back({i,j});array<array<vector<V>,17>,17> Q;
   for(int a=1;a<17;++a)for(int b=1;b<17;++b)Q[a][b]=edge(a,b,F0[i]|F0[j]);paths.push_back(move(Q));
  }
  for(int t=0;t<32;++t)if(pc(t)==4){
   int v=t<<6,w=0;for(int m:F0)if(!(m&~v))w|=m;
   if(v==w)FM.push_back(v);
  }
  for(int i=0;i<4;++i)scalar(i);
 }
 bool place(V&out,const V&C,const V&F,int d){
  int n=0,h=0;for(int w:C)if(apart(w,Di[d])){out.push_back(w);++n;h+=sr(w);}
  if(h+2<11)return false;
  array<array<int,12>,3> T;for(auto&r:T)r.fill(-1000);
  T[0][min(11,h)]=n;
  for(unsigned i=0;i<E.size();++i){
   auto [a,b]=E[i];auto&X=paths[i][K[a]][K[b]];int bm=F0[a]|F0[b];
   if(X.empty())return false;
   array<array<int,12>,3>U;for(auto&r:U)r.fill(-1000);
   for(auto&Y:X){
    int p=0,n=0,h=0;
    for(int s:Y)if(apart(s,Di[d])){out.push_back(s);++n;p+=s==bm;h+=sr(s);}
    for(int t=0;p+t<=2;++t)for(int k=0;k<=11;++k)if(T[t][k]>=0)U[t+p][min(11,k+h)]=max(U[t+p][min(11,k+h)],T[t][k]+n);
   }
   T=U;
  }
  int z=0;for(int w:F)if(apart(w,Di[d])){out.push_back(w);++z;}
  int mx=0;for(int i=0;i<=2;++i)if(T[i][11]>=0)mx=max(mx,T[i][11]+min(2-i,z));
  if(mx<30)return false;
  sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());
  for(int i=0;i<11;++i)if(count_if(out.begin(),out.end(),[&](int v){return v>>i&1;})<2)return false;
  for(int d:Di)if(count_if(out.begin(),out.end(),[&](int v){return (v&d)!=0;})<4)return false;
  maxw=max(maxw,(int)out.size());return true;
 }
 void run(){
  ++finished;
  V C=pure,F;
  for(int i=0;i<6;++i)for(int m:two[K[i]])C.push_back(m|F0[i]);
  for(int m:FM){
   bool yes=true;
   for(int j=0;j<4;++j){
    int a=0,b=0;for(int i=0;i<6;++i)if(!(F0[i]&~m)){a|=state[K[i]][j]>0;b|=state[K[i]][j]<0;}
    if(a!=b){yes=false;break;}
   }
   if(yes)F.push_back(m);
  }
  V L,M;if(!place(L,C,F,0)||!place(M,C,F,1))return;++passed;result.insert(L,M,orientation);
 }
 void dfs(int d,const array<Set,4>&U){
  ++nnode;if(d==6){run();return;}
  array<Set,4>V;
  for(int k=1;k<17;++k){
   bool ok=true;
   for(int j=0;j<4;++j){V[j]=U[j]&Test[j][d][state[k][j]+1];if(!V[j].any()){ok=false;break;}}
   if(ok){K[d]=k;dfs(d+1,V);}
  }
 }
};
int main(int argc,char**argv){
 assert(argc==2||argc==3);int only=argc==3?stoi(argv[2]):-1;
 Collect out;int n=0;
 for(int a:{-1,1})for(int b:{-1,1})for(int ww=0;ww<(a==b?2:1);++ww)
 for(int sa:{-1,1})for(int sb:{-1,1})for(int m=0;m<4;++m){
  P A{sa,sa*a*(ww?2:1)},B{sb,sb*b*(ww?1:2)};
  int j=n++;if(only!=-1&&only!=j)continue;
  Chart Z(A,B,m,out);if(all_of(Z.Init.begin(),Z.Init.end(),[](auto&S){return S.any();}))Z.dfs(0,Z.Init);
  cout<<"marked D6 chart "<<j<<" mode "<<m<<" pureD "<<Z.pure.size()<<" exact scalar word sum "<<Z.wc0<<" nodes "<<Z.nnode<<" terminal "<<Z.finished<<" passed "<<Z.passed<<" max union "<<Z.maxw<<" cumulative "<<out.size()<<endl;
 }
 assert(n==96);
 ofstream f(argv[1]);assert(f);ofstream h(string(argv[1])+".meta");assert(h);for(auto&[V,m]:out.D){auto&[A,B]=V;f<<A.size();for(int w:A)f<<" "<<w;f<<" "<<B.size();for(int w:B)f<<" "<<w;f<<" "<<m<<"\n";auto& T=out.Meta[V];h<<T.size();for(auto&z:T)for(int q:z)h<<" "<<q;h<<"\n";}cout<<"literal "<<out.size()<<endl;
}

