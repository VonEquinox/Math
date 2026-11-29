// Exact double description over Q(phi), for the Z=P° deformation cone. Four-coefficient equations consist of +/-1,+/-phi.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using U=uint32_t;using B=uint64_t;struct K{mpq_class a,b;K(long x=0):a(x),b(0){}K(mpq_class x,mpq_class y):a(move(x)),b(move(y)){}bool zero()const{return a==0&&b==0;}};
K qadd(const K&v,const K&w){return K(v.a+w.a,v.b+w.b);}K minus0(const K&v){return K(-v.a,-v.b);}K times(const K&v,const K&w){return K(v.a*w.a+v.b*w.b,v.a*w.b+v.b*w.a+v.b*w.b);}K inv(const K&v){mpq_class t=v.a*v.a+v.a*v.b-v.b*v.b;assert(t!=0);return K((v.a+v.b)/t,-v.b/t);}
int signum(const K&v){int a=sgn(v.a),b=sgn(v.b);if(!b)return a;if(!a||a==b)return b;mpq_class u=2*v.a+v.b;int c=sgn(u);if(!c||b==c)return b;mpq_class f=u*u-5*v.b*v.b;int h=sgn(f);assert(h);return h>0?c:b;}
struct R{U s=0;array<K,30>x;};struct Eq{vector<pair<int,int>>V;};K eval(const Eq&a,const R&r){K s;for(auto [j,v]:a.V){if(!(r.s>>j&1))continue;const K&z=r.x[j];if(v==1){s.a+=z.a;s.b+=z.b;}else if(v==-1){s.a-=z.a;s.b-=z.b;}else if(v==2){s.a+=z.b;s.b+=z.a+z.b;}else if(v==-2){s.a-=z.b;s.b-=z.a+z.b;}else assert(false);}return s;}
using ID=uint64_t;
constexpr ID P0[3]={1000000009ULL,1000000021ULL,1000000181ULL},RPH[3]={691504013,51197667,137841};
int dimcheck(const vector<Eq>&A,int n,U s){
 int m=__builtin_popcount(s),best=0;
 for(int run=0;run<3;run++){
  ID p=P0[run],ph=RPH[run],bas[30][30]{};int rank=0;assert(ph*ph%p==(ph+1)%p);
  for(int i=0;i<n;i++){ID row[30]{};assert(A[i].V.size()<=5);
   for(auto [j,v]:A[i].V)if(s>>j&1){int q=__builtin_popcount(s&((1u<<j)-1));row[q]=(v==1?1:v==-1?p-1:v==2?ph:p-ph);}
   for(int j=0;j<m;j++)if(row[j]){if(!bas[j][j]){for(int k=j;k<m;k++)bas[j][k]=row[k];rank++;break;}
    ID a=bas[j][j],b=row[j];for(int k=j+1;k<m;k++){ID u=row[k]*a%p,v=b*bas[j][k]%p;row[k]=u<v?u+p-v:u-v;}row[j]=0;}
  }
  best=max(best,rank);assert(best<=m-2);if(best==m-2)return 2;
 }
 // All minors of size best+1 vanish modulo all three distinct primes, hence they vanish over Q(phi) by the norm-Hadamard bound.
 return m-best;
}
int main(int ac,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);int h;while(cin>>h){vector<Eq>A(h);for(auto&a:A)for(int j=0;j<30;j++){int v;cin>>v;if(v)a.V.push_back({j,v});}reverse(A.begin(),A.end());vector<R>L(30);for(int j=0;j<30;j++){L[j].x[j]=K(1);L[j].s=1u<<j;}int mx=30;long long inspected=0;
 for(int t=0;t<h;t++){int b=t,best=INT_MAX;vector<K>V0;for(int q=t;q<h;q++){vector<K>v;int p=0,m=0;for(auto&r:L){v.push_back(eval(A[q],r));int c=signum(v.back());p+=c>0;m+=c<0;}if(p*m<best){best=p*m;b=q;V0=move(v);}}swap(A[t],A[b]);
  vector<int>P,M;vector<R>N;for(int j=0;j<(int)L.size();j++){int c=signum(V0[j]);if(c>0)P.push_back(j);else if(c<0)M.push_back(j);else N.push_back(L[j]);}
  int wr=(L.size()+63)/64;vector<vector<B>>bit(30,vector<B>(wr,~0ULL));for(int j=0;j<(int)L.size();j++)for(U s=L[j].s;s;s&=s-1)bit[__builtin_ctz(s)][j>>6]&=~(1ULL<<(j&63));unordered_map<U,bool>memo;
  auto adj=[&](U z){auto it=memo.find(z);if(it!=memo.end())return it->second;return memo[z]=dimcheck(A,t,z)==2;};
  unordered_set<U>seen;for(const auto&r:N)seen.insert(r.s);
  for(int p:P)for(int m:M){inspected++;U s=L[p].s|L[m].s;if(seen.count(s)||!adj(s))continue;R r;r.s=s;K a=V0[p],b=minus0(V0[m]);for(U x=s;x;x&=x-1){int j=__builtin_ctz(x);r.x[j]=qadd(times(a,L[m].x[j]),times(b,L[p].x[j]));}K scale=inv(r.x[__builtin_ctz(s)]);for(U x=s;x;x&=x-1){int j=__builtin_ctz(x);r.x[j]=times(r.x[j],scale);assert(signum(r.x[j])>0);}seen.insert(s);N.push_back(move(r));}
  L=move(N);mx=max(mx,int(L.size()));
 }
 sort(L.begin(),L.end(),[](const R&a,const R&b){return a.s<b.s;});cout<<L.size()<<" "<<mx<<" "<<inspected<<" ";for(auto&r:L)cout<<r.s<<" ";cout<<"\n";if(ac>1&&string(argv[1])=="vectors")for(auto&r:L){cout<<r.s;for(auto &z:r.x)cout<<" "<<z.a<<" "<<z.b;cout<<"\n";}
}}
