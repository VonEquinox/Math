#include<bits/stdc++.h>
using namespace std;
using B=__uint128_t;using V=vector<int>;using U=vector<B>;
int pc(B x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int pc(unsigned x){return __builtin_popcount(x);}
int k0(B x){uint64_t a=x;return a?__builtin_ctzll(a):64+__builtin_ctzll((uint64_t)(x>>64));}
B bt(int i){return B(1)<<i;}
struct Rule{
 array<int,4>M;
 int D,pure,shortpure;
 bool known;
 vector<int> masks;
 int d[2];
 Rule(int t,int f):known(f){
  if(t==4){M={7,8,9,10};D=15;pure=10;shortpure=8;}
  else if(t==5){M={4,8,9,10};D=31;pure=6;shortpure=5;}
  else if(t==6){M={4,5,9,10};D=63;pure=2;shortpure=2;}
  else{assert(t==2);M={7,8,9,10};D=15;pure=10;shortpure=6;}
  d[0]=(1<<M[0])|(1<<M[3]);d[1]=(1<<M[1])|(1<<M[2]);
  for(unsigned m=0;m<2048;++m){
   if(pc(m)<6||pc(m)==11)continue;
   int g=0;for(int i=0;i<4;++i)if(m>>M[i]&1)g|=1<<i;
   int k=pc((unsigned)g);
   if(k<=1||k==4||(k==2&&g!=6&&g!=9))masks.push_back(m);
  }
 }
 bool tags(int m)const{return pc((unsigned)m)<=3&&(!known||((m&d[0])!=d[0]&&(m&d[1])!=d[1]));}
};
long long checkcnt=0, ndrop=0, gone0=0,gone1=0;
int maxs04=0;
bool fits(const U&T,const U&P0,B x,B G,B S,B Rt,B Rs,B all,int N,int pc0,int pc1){
 vector<B>A,B0;for(B a:T)if(a&x)A.push_back(a);for(B p:P0)if(p&x)B0.push_back(p);
 if(A.size()<2||B0.size()<2)return false;
 const int d=N-30;const B O=G&~x;
 for(unsigned i=0;i<A.size();++i)for(unsigned j=i+1;j<A.size();++j){
  B a=A[i],b=A[j],u=a|b,v=a&b;
  if((v&O)||pc(v)>d+1)continue;
  struct A0{B p,a,b,e;};vector<A0>L;
  for(B p:B0){
   if((p&v&O)||pc(p&a)<2||pc(p&b)<2||pc(p&a)>d+2||pc(p&b)>d+2)continue;
   B z=p&~u,e=p&a&~b,f=p&b&~a;
   if(!e||!f||pc(z)<2||pc(e&G)>1||pc(f&G)>1||pc(z&G)>2)continue;
   if(pc(u|p)>d+7)continue; // true union of two triangles and one pentagon has 7 vertices
   L.push_back({p,e,f,z});
  }
  for(unsigned k=0;k<L.size();++k)for(unsigned l=k+1;l<L.size();++l){
   auto p=L[k],q=L[l];B s0=p.p|q.p,t=p.p&q.p,line=u|s0;
   if((t&O)||pc(t)>d+1||pc(line)>d+9||pc(G&~line)>21)continue;
   B aa=p.a&~q.p,ab=q.a&~p.p,ba=p.b&~q.p,bb=q.b&~p.p;
   if(!aa||!ab||!ba||!bb)continue;
   B pp=p.e&~q.p,qq=q.e&~p.p;if(pc(pp)<2||pc(qq)<2)continue;
   B ok=x|aa|ab|ba|bb|pp|qq;
   if((G&line)&~ok)continue;
   int maxshort=pc(x&S)+min(21,pc(S&~line));
   int pp0=pc(x&Rt)+max(0,21-pc(all&~(line|Rt)));
   int pp1=pc(x&Rs)+max(0,21-pc(all&~(line|Rs)));
   bool good=true;for(B k:{aa,ab,ba,bb,pp,qq}){
    const int cap=k==pp||k==qq?2:1;
    int f=pc(k&G);if(f>cap){good=false;break;}
    maxshort+=pc(k&G&S)+min(cap-f,pc(k&S&~G));
    pp0+=pc(k&G&Rt)+max(0,cap-f-pc(k&~(G|Rt)));
    pp1+=pc(k&G&Rs)+max(0,cap-f-pc(k&~(G|Rs)));
   }
   ++checkcnt;
   if(good&&maxshort>=11&&pp0<=pc0&&pp1<=pc1){maxs04=max(maxs04,pc(line));return true;}
  }
 }
 return false;
}
bool step(V&vin,const Rule&R,int light){
 for(;;){
  int n=vin.size();if(n<30){++gone0;return false;}assert(n<=127);
  B all=bt(n)-1,X=0,Rs=0,Rp=0,G=0;
  array<B,13>Z{};
  for(int i=0;i<n;++i){
   int a=vin[i];B b=bt(i);
   if(R.tags(a))X|=b;
   if(!(a&R.D)){Rp|=b;if(pc((unsigned)a)<=3)Rs|=b;}
   for(int k=0;k<11;++k)if(a>>k&1)Z[k]|=b;
   for(int k=0;k<2;++k)if(a&R.d[k])Z[11+k]|=b;
  }
  if(pc(X)<11){++gone0;return false;}if(pc(X)==11)G|=X;
  for(int j=0;j<13;++j){int q=j<11?2:4;if(pc(Z[j])<q){++gone0;return false;}if(pc(Z[j])==q)G|=Z[j];}
  if(pc(G)>30||pc(G&Rp)>R.pure||pc(G&Rs)>R.shortpure){++gone0;return false;}
  U T,P;for(int m:R.masks){
   B v=0;for(int i=0;i<n;++i)if(!(vin[i]&~m))v|=bt(i);
   int h=pc(v),e=n-30;
   if(h>=3&&h<=e+3&&pc(v&G)<=3)T.push_back(v);
   if(h>=5&&h<=e+5&&pc(v&G)<=5)P.push_back(v);
  }
  sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());
  sort(P.begin(),P.end());P.erase(unique(P.begin(),P.end()),P.end());
  if(T.size()<20||P.size()<12){++gone0;return false;}
  B A=0,C=0,D=0,E=0;
  for(B t:T){A|=t&C;C|=t;}for(B p:P){D|=p&E;E|=p;}
  B K=A&D; if(pc(K)<30||(K&G)!=G){++gone0;return false;}
  if(K!=all){V t;for(B z=K;z;z&=z-1)t.push_back(vin[k0(z)]);ndrop+=n-t.size();vin.swap(t);continue;}
  if(light)return true;
  B E0=0;
  for(int c=0;c<n;++c){
   B cc=bt(c);
   if(fits(T,P,cc,G|cc,X,Rp,Rs,all,n,R.pure,R.shortpure))E0|=cc;
   else if(cc&G){++gone1;return false;}
  }
  if(pc(E0)<30){++gone1;return false;}
  if(E0==all)return true;
  V t;for(B z=E0;z;z&=z-1)t.push_back(vin[k0(z)]);ndrop+=n-t.size();vin.swap(t);
 }
}

bool includes(int s,int m){return (s&m)==m;}
long long gdrop=0,gshort=0,gmatch=0,deadboth=0,iterations=0;
bool reach(int a,int b,int bad,int other){
 if(!includes(a,bad))return a==b;
 return !(b&~(a|other))&&(b&other&~a)&&!includes(b,bad);
}
bool transfer(V&A,const V&B1,int bad,int other){
 V C;for(int x:A)if(any_of(B1.begin(),B1.end(),[&](int y){return reach(x,y,bad,other);}))C.push_back(x);
 gdrop+=A.size()-C.size();bool t=A!=C;A.swap(C);return t;
}
int matching(const V&A,const V&B1,int bad,int other){
 vector<vector<int>> X(A.size());for(unsigned i=0;i<A.size();++i)for(unsigned j=0;j<B1.size();++j)if(reach(A[i],B1[j],bad,other))X[i].push_back(j);
 vector<int>L(B1.size(),-1);int f=0;
 for(unsigned i=0;i<A.size();++i){
  vector<bool> checked(B1.size(),false);
  auto dfs=[&](auto&&self,int k)->bool{
   for(int j:X[k])if(!checked[j]){checked[j]=true;if(L[j]<0||self(self,L[j])){L[j]=k;return true;}}
   return false;
  };
  f+=dfs(dfs,i);if(f>=30)return f;
 }
 return f;
}
bool balance(V&A,V&B0,const Rule&R,map<V,V>&cache){
 const int d0=R.d[0],d1=R.d[1];
 for(;;){
  ++iterations;
  for(auto*v:{&A,&B0}){
   auto it=cache.find(*v);
   if(it==cache.end()){
    V V0=*v;if(!step(V0,R,0))V0.clear();it=cache.emplace(*v,V0).first;
   }
   *v=it->second;if(v->empty()){++deadboth;return false;}
  }
  V S;set_intersection(A.begin(),A.end(),B0.begin(),B0.end(),back_inserter(S));
  if(count_if(S.begin(),S.end(),[&](int m){return R.tags(m);})<11){++gshort;return false;}
  bool a=transfer(A,B0,d1,d0),b=transfer(B0,A,d0,d1);
  if(A.size()<30||B0.size()<30){++deadboth;return false;}
  if(!a&&!b)break;
 }
 if(matching(A,B0,d1,d0)<30||matching(B0,A,d0,d1)<30){++gmatch;return false;}
 return true;
}

namespace markcanon {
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
W canon(const W&W0,array<int,11>*rename){
 C c{0,0,0,0,2,2,1,1,1,3,3};c=refine(W0,c);
 P q{11,11,11,11};vector<P>J;
 for(auto&p:G){
  P t;for(int i=0;i<4;++i)t[i]=c[M[p[i]]];if(t<q){q=t;J.clear();}if(t==q)J.push_back(p);
 }
 W ans;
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
   sort(W1.begin(),W1.end());if(ans.empty()||W1<ans){ans=move(W1);*rename=A;}
  };dfs(dfs,0);
 }
 return ans;
}

}

void emit(const V&A,ofstream&o){o<<A.size();for(int w:A)o<<" "<<w;}
int main(int argc,char**argv){
 assert(argc==4);Rule R(6,1);
 ifstream f(argv[1]),req(argv[2]);ofstream o(argv[3]);assert(f&&o&&req);
 set<V> needed;int p,q,g;
 while(req>>p){V A(p);for(int&i:A)req>>i;needed.insert(A);}
 assert(needed.size()==128);
 map<V,V>cache;
 map<tuple<V,V,int>,set<array<int,3>>> output;
 ifstream meta(string(argv[1])+".meta");assert(meta);
 ofstream mt(string(argv[3])+".meta");assert(mt);
 long long total=0, passed=0,kept=0;
 while(f>>p){
  V A(p);for(int&i:A)f>>i;f>>q;V B(q);for(int&i:B)f>>i;f>>g;
  ++total;int q;meta>>q;assert(q>=1);vector<array<int,3>> metaT(q);for(auto &t:metaT)for(int&x:t)meta>>x;
  if(!balance(A,B,R,cache))continue;
  ++passed;int s=0;
  if(B.size()<A.size()||(B.size()==A.size()&&B<A)){swap(A,B);s=1;}
  array<int,11>P;
  auto K=markcanon::canon(markcanon::W(A.begin(),A.end()),&P);
  V C(K.begin(),K.end());
  if(!needed.count(C))continue;
  auto mu=[&](int m){int r=0;for(int k=0;k<11;++k)if(m>>k&1)r|=P[k];return r;};
  for(int &b:B)b=mu(b);
  sort(B.begin(),B.end());
  int newd=mu(R.d[s]),newdb=mu(R.d[1-s]);
  assert((newd==R.d[0]||newd==R.d[1])&&(newdb==R.d[0]||newdb==R.d[1])&&newd!=newdb);
  assert(all_of(C.begin(),C.end(),[&](int x){return !includes(x,newd);}));
  assert(all_of(B.begin(),B.end(),[&](int x){return !includes(x,newdb);}));
  auto &U=output[{C,B,newd}];
  for(auto &m:metaT){
   int x=(m[0]>0?1:-1)*mu(abs(m[0])),y=(m[1]>0?1:-1)*mu(abs(m[1]));
   if(abs(x)>abs(y))swap(x,y);
   assert(x>0||y>0);
   U.insert({x,y,__builtin_ctz((unsigned)P[m[2]])});
  }
  ++kept;
 }
 set<V>covered;
 size_t unique=0;
 for(auto&[key,L]:output){const auto&[a,b,d]=key;covered.insert(a);
  o<<d<<" ";emit(a,o);o<<" ";emit(b,o);o<<"\n";
  mt<<L.size();for(auto &z:L)for(int q:z)mt<<" "<<q;mt<<"\n";unique+=L.size();
 }
 cout<<"explicit signed pair+shore modes "<<unique<<"\n";
 assert(covered==needed);
 cout<<"PASS paired actual optional atlas: "<<total<<" input, "<<passed<<" balanced, "<<kept<<" matched, "<<output.size()<<" distinct paired records on "<<covered.size()<<" known needed literal dictionaries\n";
}
