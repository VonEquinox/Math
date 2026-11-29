// Exact sparse-integer A verifier. Input the integer rhombus incidence rows and their four-coordinate target blocks,
// all intrinsic zero-flat candidates and any extra positive annihilators. No floating point, no solver dependency.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using U32=uint32_t;using T=unsigned __int128;
constexpr U P=1000000007ULL,Q=(1ULL<<61)-1;
template<U q> inline U diffprod(U a,U b,U c,U d){if constexpr(q==P){U v=a*b%q,w=c*d%q;return v>=w?v-w:v+q-w;}else{T A=T(a)*b,D=T(c)*d;U v=(U(A)&q)+U(A>>61),w=(U(D)&q)+U(D>>61);if(v>=q)v-=q;if(w>=q)w-=q;return v>=w?v-w:v+q-w;}}
template<U q> struct Basis{U a[32][32]{};int n,r=0;Basis(int n):n(n){};void red(U v[32])const{for(int j=0;j<n;j++)if(v[j]){if(!a[j][j])return;U t=v[j],u=a[j][j];for(int k=j+1;k<n;k++)v[k]=diffprod<q>(v[k],u,t,a[j][k]);v[j]=0;}}bool add(U v[32]){red(v);for(int j=0;j<n;j++)if(v[j]){copy(v,v+n,a[j]);r++;return true;}return false;}};
U modpow(U x,U n){U s=1;while(n){if(n&1)s=s*x%P;x=x*x%P;n>>=1;}return s;}
struct F{U32 cols,pos,ex;};
int main(){int nd,na,nf,ncert;while(cin>>nd){vector<int>D(nd);for(int&x:D)cin>>x;array<U32,30>B;for(U32 &x:B)cin>>x;cin>>na;vector<array<int,32>>A(na);Basis<P> M(32);for(auto&a:A){U v[32]{};int nz=0;for(int j=0;j<32;j++){cin>>a[j];assert(abs(a[j])<=1);nz+=a[j]!=0;v[j]=(P+a[j])%P;}assert(nz==4);M.add(v);}
 assert(M.r<=25);vector<int>free;for(int j=0;j<32;j++)if(!M.a[j][j])free.push_back(j);int dim=free.size();U W[32][32]{};for(int k=0;k<dim;k++){W[free[k]][k]=1;for(int h=31;h>=0;h--)if(M.a[h][h]){U v=0;for(int j=h+1;j<32;j++)v=(v+M.a[h][j]*W[j][k])%P;W[h][k]=(P-v)%P*modpow(M.a[h][h],P-2)%P;}}
 cin>>nf;unordered_map<U32,F>X;for(int i=0;i<nf;i++){U32 a,b,c,d;cin>>a>>b>>c>>d;assert(X.emplace(~a,F{b,c,d}).second);assert(!(c&~a));}
 unordered_set<U32>S{0};unordered_map<U32,U32>C;vector<U32>todo={0};
 auto cl=[&](U32 x){auto t=C.find(x);if(t!=C.end())return t->second;Basis<P>L(dim);for(U32 v=x;v;v&=v-1){U h[32];copy(W[__builtin_ctz(v)],W[__builtin_ctz(v)]+dim,h);L.add(h);}U32 s=x;if(L.r==dim)s=~0U;else for(int j=0;j<32;j++)if(!(x>>j&1)){U h[32];copy(W[j],W[j]+dim,h);L.red(h);if(!any_of(h,h+dim,[](U u){return u!=0;}))s|=1u<<j;}C[x]=s;return s;};
 while(!todo.empty()){U32 h=todo.back();todo.pop_back();for(U32 b:B)if(b&~h){U32 a=cl(h|b);if(a==~0U||!S.insert(a).second)continue;auto it=X.find(a);assert(it!=X.end());U32 c=0,v=0;for(int j=0;j<30;j++){if(!(B[j]&~a))c|=1u<<j;if(!(B[j]&it->second.pos))v|=1u<<j;}assert(c==it->second.cols&&v==it->second.ex);todo.push_back(a);}}
 assert(S.size()==X.size()+1);cin>>ncert;for(int i=0;i<ncert;i++){U32 raw;int m;cin>>raw>>m;auto q=X.find(~raw);assert(q!=X.end());U32 bad=raw^q->second.pos;assert(__builtin_popcount(bad)==m);U y[32]{},l1=0;for(U32 v=bad;v;v&=v-1){int j=__builtin_ctz(v);cin>>y[j];assert(y[j]>0&&y[j]<Q/(1ULL<<25));l1+=y[j];}assert(l1<Q/(1ULL<<25));Basis<Q>H(32);for(auto &a:A){U v[32]{};for(int j=0;j<32;j++)if(raw>>j&1)v[j]=(Q+a[j])%Q;H.add(v);}int old=H.r;H.add(y);assert(H.r==old);}
 assert(cin);cout<<"PASS rational Hadamard flats "<<nf<<" positive-mask relations "<<ncert<<" dim "<<dim<<" D";for(int j:D)cout<<" "<<j;cout<<"\n";}
}
