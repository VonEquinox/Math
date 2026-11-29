// Exhaust all origin-avoiding Boolean affine traces by one-dimensional quotient directions.
// n<=6, unsigned bit m denotes original vertex of integer mask m (zero flagged and removed).
// 0/1 affine-coordinate minors of order <=7 have Hadamard bound 7^(7/2)<65521,
// so rank over this prime equals real rank on every point subset, including the origin.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;constexpr int P=65521;int inv[P],n,N;using V=array<unsigned short,7>;V pts[64];
int pop(U a){return __builtin_popcountll(a);}int ix(U a){return __builtin_ctzll(a);}
struct B{V a[7]{};void norm(V&v,int j){int z=inv[v[j]];for(int k=j;k<=n;k++)v[k]=(uint64_t(v[k])*z)%P;}
 V red(V v){for(int j=0;j<=n;j++)if(v[j]&&a[j][j]){unsigned z=v[j];for(int k=j;k<=n;k++)v[k]=(v[k]+U(P-z)*a[j][k])%P;}return v;}
 void add(V v){v=red(v);for(int j=0;j<=n;j++)if(v[j]){norm(v,j);a[j]=v;break;}}};
int main(int ac,char**av){if(ac<3)return 2;n=atoi(av[1]);if(n<2||n>6)return 2;int mx=atoi(av[2]);N=1<<n;inv[1]=1;for(int i=2;i<P;i++)inv[i]=P-int(U(P/i)*inv[P%i]%P);
 for(int m=0;m<N;m++){for(int i=0;i<n;i++)pts[m][i]=m>>i&1;pts[m][n]=1;}int fac[8]={1},wt[64]{};for(int k=1;k<=n;k++)fac[k]=fac[k-1]*k;for(int j=1;j<N;j++){int k=pop(j);wt[j]=fac[k-1]*fac[n-k];}
 unordered_set<U>S{0};for(int h=1;h<=mx;h++){
  unordered_set<U>T;for(U m:S){B b;for(U v=m;v;v&=v-1)b.add(pts[ix(v)]);map<V,U>bucket;
   for(int j=0;j<N;j++)if(!(m>>j&1)){V r=b.red(pts[j]);int p=0;while(p<=n&&!r[p])++p;assert(p<=n);b.norm(r,p);bucket[r]|=U(1)<<j;}
   for(auto&[v,k]:bucket)if((k&1)==0)T.insert(m|k);
  }S.swap(T);map<int,int> bestp;map<pair<int,int>,int> freqp;U topbit=U(1)<<(N-1);for(int i=0;i<n;i++)topbit|=U(1)<<(1<<i);map<int,long long,greater<int>>freq;map<int,U,greater<int>>sample;
  for(U m:S){int w=0;for(U x=m;x;x&=x-1)w+=wt[ix(x)];freq[w]++;if(ac>3)freqp[{pop(m&topbit),w}]++;sample.emplace(w,m);bestp[pop(m&topbit)]=max(bestp[pop(m&topbit)],w);}
  cout<<"n "<<n<<" rank "<<h<<" traces "<<S.size()<<" top (numerators over "<<fac[n]<<")";int k=0;for(auto&[w,c]:freq){cout<<" ["<<w<<":"<<c<<":"<<sample[w]<<"]";if(++k==8)break;}cout<<" ; by singleton count";for(auto [key,v]:bestp)cout<<" ["<<key<<":"<<v<<"]";cout<<endl;if(ac>3)for(auto [pw,c]:freqp)cout<<"CELL "<<n<<" "<<h<<" "<<pw.first<<" "<<pw.second<<" "<<c<<endl;
 }}
