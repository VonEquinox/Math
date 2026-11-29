#include<bits/stdc++.h>
using namespace std;using V=array<int,4>;const V O{};const int p=241;using U=uint32_t;int inv0[p],phi;
int md(int a){a%=p;return a<0?a+p:a;}V ad(V a,V b){for(int i=0;i<4;i++)a[i]=md(a[i]+b[i]);return a;}V su(V a,V b){for(int i=0;i<4;i++)a[i]=md(a[i]-b[i]);return a;}V sc(V a,int y){for(int&i:a)i=md(i*y);return a;}
U key(V a){U v=0;for(int i:a)v=v*p+i;return v;}
V P[30];unordered_map<U,int>native;unordered_map<U,vector<V>>cand;pair<V,int>nm(V v){int i=0;while(i<4&&!v[i])i++;if(i==4)return {O,0};int x=v[i];return {sc(v,inv0[x]),x};}
int mat(V v){if(v==O)return -2;if(!v[3])return -1;auto k=native.find(key(sc(v,inv0[v[3]])));return k==native.end()?-1:k->second;}
void init(){for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(md(i*j)==1){inv0[i]=j;break;}for(int j=0;j<p;j++)if(md(j*j-j-1)==0)phi=j;assert(phi);for(int i=0;i<30;i++)assert(native.emplace(key(P[i]),i).second);
 }  // alternative lookup computes chord lifts on demand, not a pre-enumerated finite projective-line atlas.
const vector<V>& testch(V d){
 const auto k=key(d);auto z=cand.find(k);if(z!=cand.end())return z->second;
 auto &v=cand[k];for(int i=0;i<30;i++)for(int j=0;j<30;j++)if(i!=j){
 V dx=su(P[i],P[j]);int t=0;while(!dx[t])t++;assert(t<3);
 int b=md((d[t]-d[3]*P[i][t])*inv0[dx[t]]);int a=md(b+d[3]);V w=sc(P[i],a);
 if(su(w,sc(P[j],b))==d)v.push_back(w);
 }sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());return v;
}
V seedD(int a,int b,int c,int d){array<array<int,4>,4>m{};for(int j=0;j<4;j++)m[j]={P[b][j],P[c][j],md(-P[d][j]),P[a][j]};int row=0;
 for(int j=0;j<3;j++){int x=row;while(x<4&&!m[x][j])x++;assert(x<4);swap(m[x],m[row]);int v=inv0[m[row][j]];for(auto&y:m[row])y=md(y*v);for(int z=0;z<4;z++)if(z!=row){int t=m[z][j];for(int k=0;k<4;k++)m[z][k]=md(m[z][k]-t*m[row][k]);}row++;}assert(m[3][3]==0);return su(sc(P[b],m[0][3]),P[a]);}
struct State{array<V,10>a[2];int n[2]={2,3};U used=0;};
State start(array<pair<int,int>,3>s){State t;auto [a,b]=s[0];auto[c,d]=s[1];V D=seedD(a,b,c,d);t.a[0][0]=O;t.a[0][1]=D;for(int j=0;j<3;j++){auto[x,y]=s[j];auto dx=su(P[y],P[x]);int i=0;while(i<4&&!dx[i])i++;assert(i<3);int v=md((D[i]-D[3]*P[x][i])*inv0[dx[i]]),u=md(v-D[3]);assert(u&&v&&ad(sc(P[x],u),D)==sc(P[y],v));t.a[1][j]=sc(P[x],u);t.used|=(U(1)<<x)|(U(1)<<y);}assert(__builtin_popcount(t.used)==6);return t;}
struct Node{map<pair<int,int>,int>nx;vector<int>ids;};vector<Node>tr(1);int nn=0;vector<long long>hits;long long calls=0;ofstream log1;int maxhits=500000;array<pair<int,int>,3>seed;int total=0;
void dfs(int ni,State&t){calls++;for(int id:tr[ni].ids){hits[id]++;assert(hits[id]<=maxhits);log1<<id<<" "<<hits[id]<<" "<<t.n[0]<<" "<<t.n[1];for(auto[a,b]:seed)log1<<" "<<a<<" "<<b;for(int d=0;d<2;d++)for(int i=0;i<t.n[d];i++)for(int x:t.a[d][i])log1<<" "<<x;log1<<"\n";}
 for(auto [tk,vv]:tr[ni].nx){int side=tk.first,other=1-side,mask=tk.second;vector<int>ix;for(int a=mask;a;a&=a-1)ix.push_back(__builtin_ctz(a));assert(ix.size()>=2&&ix.back()<t.n[other]);int i0=-1;V base;const vector<V>*best=nullptr;int scale=0;vector<V>zero{O};bool bad=0;
  for(int ii=0;ii<ix.size()&&!bad;ii++)for(int jj=0;jj<ii;jj++){int i=ix[ii],j=ix[jj];V dt=su(t.a[other][i],t.a[other][j]);auto[nm0,raw]=nm(dt);const vector<V>*ls=nullptr;if(!raw)ls=&zero;else{const auto& c=testch(nm0);if(c.empty()){bad=1;break;}ls=&c;}if(!best||ls->size()<best->size())best=ls,scale=raw,i0=i,base=t.a[other][i];}if(bad)continue;assert(best);
  for(auto a:*best){V w=su(sc(a,scale),base);U used=t.used;bool ok=1;for(int j:ix){int v=mat(ad(w,t.a[other][j]));if(v==-1||(v>=0&&(used>>v&1))){ok=0;break;}if(v>=0)used|=U(1)<<v;}if(!ok)continue;U old=t.used;t.used=used;t.a[side][t.n[side]++]=w;dfs(vv,t);t.n[side]--;t.used=old;}
 }}
int main(int ac,char**av){assert(ac>=4);ifstream a(av[1]),b(av[2]);log1.open(av[3]);int ph=0;for(int v=0;v<p;v++)if(md(v*v-v-1)==0)ph=v;for(V&v:P){for(int j=0;j<3;j++){int c,k;a>>c>>k;v[j]=md(c+ph*k);}v[3]=1;}init();int f,h,q,n;while(b>>f>>h>>q>>n){assert(f==nn++);int i=0;while(n--){int s,m;b>>s>>m;auto k=make_pair(s,m);if(!tr[i].nx.count(k)){int u=tr.size();tr[i].nx[k]=u;tr.push_back({});}i=tr[i].nx[k];}tr[i].ids.push_back(f);}hits.resize(nn);a>>total;cerr<<"metric geometric seed trees graph IDs "<<nn<<" distinct ordered closure prefixes "<<tr.size()<<" modular projective chord keys "<<cand.size()<<" root count "<<total<<endl;
 int sh=ac>4?atoi(av[4]):0,mod=ac>5?atoi(av[5]):1;for(int k=0;k<total;k++){for(auto&[x,y]:seed)a>>x>>y;if(k%mod!=sh)continue;auto s=start(seed);dfs(0,s);if(k%500==0)cerr<<"root through "<<k<<" prefix calls "<<calls<<" surviving graph IDs "<<count_if(hits.begin(),hits.end(),[](long long z){return z>0;})<<endl;}assert(a);long long mm=accumulate(hits.begin(),hits.end(),0LL);cout<<"PASS mod "<<p<<" root phi "<<phi<<" chart shard "<<sh<<"/"<<mod<<" graph types "<<nn<<" search paths "<<calls<<" modular candidate leaves "<<mm<<" distinct possibly open "<<count_if(hits.begin(),hits.end(),[](long long z){return z>0;})<<"\n";for(int i=0;i<nn;i++)if(hits[i])cout<<"mod-open "<<i<<" "<<hits[i]<<"\n";}
