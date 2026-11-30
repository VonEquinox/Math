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

struct CNF{
 long long lines=0;int t=0,one=0;string out;vector<int>vec;
 int var(){return ++t;}
 void number(int v){char s[15];auto q=to_chars(s,s+15,v);out.append(s,q.ptr);out.push_back(' ');}
 void clause(span<const int>x){
  for(int j:x)if(j==one)return;
  for(int j:x)if(j!=-one)number(j);out+="0\n";++lines;
 }
 void clause(initializer_list<int>x){clause(span<const int>(x.begin(),x.size()));}
 CNF(){out.reserve(8*1024*1024);one=var();out+="1 0\n";++lines;}
 vector<int> th(const V&L,int k){
  V a(k+1,-one),b(k+1);a[0]=b[0]=one;
  for(int x:L){
   for(int s=1;s<=k;++s){
    int u=a[s],w=a[s-1],y;
    if(w==-one)y=-one;
    else if(u==-one&&w==one)y=x;
    else{y=var();clause({-u,y});clause({-x,-w,y});clause({-y,u,x});clause({-y,u,w});}
    b[s]=y;
   }
   a.swap(b);
  }
  return a;
 }
 void small_atleast(const V&L,int k){clause({th(L,k)[k]});}
 void atmost(const V&L,int k){clause({-th(L,k+1)[k+1]});}
 void eq(const V&L,int k,int v){
  V a=th(L,k+1);clause({-v,a[k]});clause({-v,-a[k+1]});
 }
 void write(const string&fn){
  ofstream f(fn,ios::binary);if(!f)throw runtime_error("cannot write CNF");
  f<<"p cnf "<<t<<" "<<lines<<"\n";f.write(out.data(),out.size());
  cout<<t<<" "<<lines<<" "<<out.size()<<endl;
 }
};
const B dummy=0;
V vars(const V&A,B w,bool negative=false){
 V X;X.reserve(pc(w));for(B x=w;x;x&=x-1)X.push_back(negative?-A[k0(x)]:A[k0(x)]);return X;
}
void encode(const V&C,const Rule&R,const string&fn,bool extra){
 assert(C.size()>=30&&C.size()<=127);
 const int n=C.size(),d=n-30;
 B tags=0,PS=0,Pt=0;
 array<B,13>Z{};
 map<int,B> E;map<int,int> pureIndex;
 CNF F;V vv, face[2];
 for(int i=0;i<n;++i){
  int m=C[i];B z=bt(i);vv.push_back(F.var());
  if(R.tags(m))tags|=z;
  if(!(m&R.D)){Pt|=z;if(pc((unsigned)m)<=3)PS|=z;}
  for(int j=0;j<11;++j)if(m>>j&1)Z[j]|=z;
  for(int j=0;j<2;++j)if(m&R.d[j])Z[11+j]|=z;
  int w=m&~R.D;
  if(pc((unsigned)w)==3){E[w]|=z;if(w==m)pureIndex[w]=i;}
 }
 F.eq(vars(vv,bt(n)-1,true),d,F.one);
 F.small_atleast(vars(vv,tags),11);
 for(int j=0;j<13;++j)F.small_atleast(vars(vv,Z[j]),j<11?2:4);
 if(pc(Pt)>R.pure)F.atmost(vars(vv,Pt),R.pure);
 if(pc(PS)>R.shortpure)F.atmost(vars(vv,PS),R.shortpure);

 if(R.D==63){
  V selectors;
  for(int a:{3,5,6,9,10,12}){
   int b=15^a,t=F.var();selectors.push_back(t);
   B z=0;
   for(int j=0;j<n;j++){
    int m=C[j];if(m&a)z|=bt(j);
    if((m&a)==a||((m&b)==b&&m!=b))F.clause({-t,-vv[j]});
   }
   if(pc(z)>21)F.clause({-t,-F.th(vars(vv,z),22)[22]});
  }
  F.clause(selectors);
 }


 if(R.D==63){
  // Source D after actual H7 transport has rank-three full quotient and
  // six true labels on its residual plane. Each of the six possible 2+3
  // charges must be FORCED in a transportation table for some native.
  const int X=1984, marked=1536; // slots6..10, marked exterior9,10
  V modes; 
  for(int small=0;small<2048;++small)if((small&~X)==0&&pc((unsigned)small)==2&&pc((unsigned)(small&marked))!=1){
   int large=X^small;int shapeCount=0,shortCount=0;
   array<int,11> av{};array<int,2> ad{};
   vector<int> bad,allowed;
   V A,B0;
   for(int i=6;i<11;++i){if(small>>i&1)A.push_back(i);else B0.push_back(i);}
   assert(A.size()==2&&B0.size()==3);
   array<int,6> possible{};
   for(int i=0;i<n;++i){
    const int m=C[i],e=m&X;
    if(e&&(!(e&small)||!(e&large))){bad.push_back(i);continue;}
    allowed.push_back(i);++shapeCount;shortCount+=R.tags(m);
    for(int l=0;l<11;++l)av[l]+=m>>l&1;
    for(int l=0;l<2;++l)ad[l]+=!!(m&R.d[l]);
    for(int u=0;u<2;++u)for(int v=0;v<3;++v)possible[3*u+v]+=((e>>A[u]&1)&&(e>>B0[v]&1));
   }
   if(shapeCount<30||shortCount<11||*min_element(av.begin(),av.end())<2||min(ad[0],ad[1])<4||*min_element(possible.begin(),possible.end())<1)continue;
   const int sg=F.var();modes.push_back(sg);
   for(int i:bad)F.clause({-sg,-vv[i]});
   array<V,6> witnesses;
   for(int i:allowed){
    int e=C[i]&X;int two2=pc((unsigned)(e&small))==2&&pc((unsigned)(e&large))==2;
    array<int,6> z{};int h=-1,k=-1;
    for(int u=0;u<2;++u)for(int v=0;v<3;++v)if((e>>A[u]&1)&&(e>>B0[v]&1)){
     int j=3*u+v,t=vv[i];
     if(two2){t=F.var();z[j]=t;F.clause({-t,vv[i]});if(v!=h){k=h;h=v;}}
     witnesses[j].push_back(t);
    }
    if(two2){assert(h>=0&&k>=0&&h!=k);F.clause({-z[h],-z[3+k]});F.clause({-z[k],-z[3+h]});}
   }
   for(auto &w:witnesses){w.push_back(-sg);F.clause(w);}
  }
  F.clause(modes);
 }

 int kmax=R.D==63?6:R.D==31?5:4;
 for(auto [w,x]:E){
  if(pc(x)>kmax)F.atmost(vars(vv,x),kmax);
  if(pureIndex.count(w)){
   int s=pureIndex[w];for(B z=x^bt(s);z;z&=z-1)F.clause({-vv[s],-vv[k0(z)]});
  }
 }
 vector<pair<int,B>> M;
 set<B>T;for(int m:R.masks){B t=0;for(int i=0;i<n;++i)if(!(C[i]&~m))t|=bt(i);if(pc(t)>=3)T.insert(t);}
 V fv;
 for(int k=0;k<2;++k){
  int e=k==0?3:5;
  for(B t:T){
   int b=pc(t);if(b<e||b>d+e)continue;
   int v=F.var();fv.push_back(v);face[k].push_back(v);M.push_back({e,t});
   F.eq(vars(vv,t,true),b-e,v);
  }
 }
 if(extra){
  F.eq(face[0],20,F.one);F.eq(face[1],12,F.one);
 }
 for(int i=0;i<n;++i)for(int k:{3,5}){
  V U;for(int j=0;j<(int)M.size();++j)if(M[j].first==k&&(M[j].second&bt(i)))U.push_back(fv[j]);
  F.eq(U,2,vv[i]);
 }
 map<B,V> P;
 for(int i=0;i<(int)M.size();++i){
  auto [b,x]=M[i];
  for(int j=0;j<i;++j){
   auto [c,y]=M[j];B w=x&y;if(!w)continue;
   auto t=P.find(w);if(t==P.end())t=P.emplace(w,F.th(vars(vv,w),3)).first;
   const V&q=t->second;int a=-fv[i],z=-fv[j];
   if(b==c)F.clause({a,z,-q[2]});
   else{F.clause({a,z,-q[3]});F.clause({a,z,-q[1],q[2]});}
  }
 }
 F.write(fn);
}
int main(int argc,char**argv){
 assert(argc==6);Rule R(stoi(argv[1]),stoi(argv[2]));int extra=stoi(argv[3]);ifstream f(argv[4]);assert(f);int n;f>>n;V C(n);
 for(int&m:C)f>>m;
 assert(is_sorted(C.begin(),C.end())&&adjacent_find(C.begin(),C.end())==C.end());
 encode(C,R,argv[5],extra);
}

