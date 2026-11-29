// Given actual 7/21/35 residual point targets and fixed quartet SUPPORT totals recover actual cuts and signs.
// Search only signs on each native low atom. Unconditional GF(2) span suffix test and individual 0/2 edge quotas.
namespace orientation {
using namespace std;using B=uint32_t;
struct Atom{int q,mask;vector<int>local;vector<array<int,21>>delta;vector<B>par;};
struct Check{
 int qto[128]{},edge[7][7]{},cutn{};array<int,21>base{},amt{};array<int,128>tgt{},basehits{};vector<Atom>gs;vector<array<B,21>>sf;vector<B>sh;vector<array<int,21>>mn,mx;vector<int>sel;long long calls=0;
 static void ins(array<B,21>&s,B v){for(int i=20;i>=0;i--)if(v>>i&1){if(s[i])v^=s[i];else{s[i]=v;return;}}}
 static bool within(const array<B,21>&s,B v){for(int i=20;i>=0;i--)if(v>>i&1){if(!s[i])return false;v^=s[i];}return true;}
 int h1(int mask,int minus,int z){int in=__builtin_popcount((unsigned)(mask&z))-2*((minus&z)!=0);return in==1;}
 bool dfs(int z,B need){calls++;if(!within(sf[z],need^sh[z]))return false;for(int k=0;k<21;k++){int x=base[k]+amt[k];int l=x+mn[z][k],h=x+mx[z][k];if(!((l<=0&&h>=0)||(l<=2&&h>=2)))return false;}
 if(z==gs.size()){array<int,21>y;int p=0;for(int k=0;k<21;k++){int v=base[k]+amt[k];if(v!=0&&v!=2)return false;y[k]=v/2;p+=y[k];}if(p!=cutn)return false;
  // Independently reconstruct every true short-side row. No sufficient lower-test assumption.
  for(int v=1;v<128;v++)if(__builtin_popcount((unsigned)v)<=3){int g=basehits[v];for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(((v>>i)^(v>>j))&1)g+=y[edge[i][j]];for(int i=0;i<gs.size();i++){auto&a=gs[i];int code=a.local[sel[i]];for(int k=0;k<a.q;k++){int j=code&7;code>>=3;g+=h1(a.mask,1<<j,v);}}if(g!=tgt[v])return false;}return true;}
 auto&a=gs[z];for(int j=0;j<a.delta.size();j++){for(int k=0;k<21;k++)amt[k]+=a.delta[j][k];sel[z]=j;bool yes=dfs(z+1,need^a.par[j]);for(int k=0;k<21;k++)amt[k]-=a.delta[j][k];if(yes)return true;}return false;}
 bool solve(int p,const array<int,128>&g,const array<int,128>&hi,const array<int,128>&Q){cutn=p;tgt=g;basehits=hi;int t=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){edge[i][j]=edge[j][i]=t;base[t++]=g[1<<i]+g[1<<j]-g[(1<<i)|(1<<j)]-hi[1<<i]-hi[1<<j]+hi[(1<<i)|(1<<j)];}
 for(int F=1;F<128;F++)if(Q[F]){assert(__builtin_popcount((unsigned)F)==4&&Q[F]<=4);Atom a;a.mask=F;a.q=Q[F];vector<int>v;for(int i=0;i<7;i++)if(F>>i&1)v.push_back(i);for(int i:v)for(int j:v)if(i<j)base[edge[i][j]]-=2*a.q;
  array<int,21>x{};auto go=[&](auto&&self,int b,int st,int code)->void{if(b==a.q){a.local.push_back(code);a.delta.push_back(x);B z=0;for(int e=0;e<21;e++)z|=B(x[e]&1)<<e;a.par.push_back(z);return;}for(int k=st;k<4;k++){int i=v[k];for(int j:v)if(j!=i)x[edge[i][j]]++;self(self,b+1,k,code|(i<<(3*b)));for(int j:v)if(j!=i)x[edge[i][j]]--;}};go(go,0,0,0);gs.push_back(a);}
 sort(gs.begin(),gs.end(),[](auto&a,auto&b){return a.q>b.q;});int G=gs.size();sf.resize(G+1);sh.resize(G+1);mn.resize(G+1);mx.resize(G+1);sel.resize(G);for(int i=G-1;i>=0;i--){auto&a=gs[i];sf[i]=sf[i+1];sh[i]=sh[i+1]^a.par[0];for(B v:a.par)ins(sf[i],v^a.par[0]);for(int e=0;e<21;e++){int l=10000,h=0;for(auto&v:a.delta)l=min(l,v[e]),h=max(h,v[e]);mn[i][e]=mn[i+1][e]+l;mx[i][e]=mx[i+1][e]+h;}}
 B need=0;for(int e=0;e<21;e++)need|=B((base[e]%2+2)%2)<<e;return dfs(0,need);}
};}
