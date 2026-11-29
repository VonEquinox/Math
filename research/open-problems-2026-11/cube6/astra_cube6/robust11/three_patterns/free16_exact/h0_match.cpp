/* Positive proposal generator; HNF modular signatures are only a search aid and may subsequently be rebuilt fresh. */
#include <bits/stdc++.h>
using namespace std;using u64=unsigned long long;
struct S{int a=0,b=0,c=0,d=0,e=0;};
int badd[15625][6],invb[15625];int g5[6]={1,5,25,125,625,3125};
inline int plusb(int a,int b){int z=0;for(int i=0;i<6;i++)z+=g5[i]*((badd[a][i]+badd[b][i])%5);return z;}
S add(S x,S y){return {x.a^y.a,plusb(x.b,y.b),(x.c+y.c)%12,x.d+y.d,x.e+y.e};}
S neg(S x){return {x.a,invb[x.b],(12-x.c)%12,-x.d,-x.e};}
uint64_t code(S x){assert(abs(x.d)<100&&abs(x.e)<100);return (u64)x.a|((u64)x.b<<16)|((u64)x.c<<30)|((u64)(x.d+100)<<34)|((u64)(x.e+100)<<42);}
int wt(int s){int a=__builtin_popcount(s);return min(a,7-a);}
S D[64],K;int PP[21],TT[35],ns[2];long long counts;
struct M{S v;uint64_t id;};
void gen(vector<M>&L,int remP,int remT,int start,uint64_t id,S curr){
 if(remP>0){for(int i=start;i<ns[0];i++)gen(L,remP-1,remT,remP==1?0:i,(id<<6)|PP[i],add(curr,D[PP[i]]));}
 else if(remT>0){for(int i=start;i<ns[1];i++)gen(L,0,remT-1,i,(id<<6)|TT[i],add(curr,D[TT[i]]));}
 else L.push_back({curr,id});
}
int main(int argc,char**argv){
 if(argc<3)return 1;ifstream f(argv[1]);string dummy;getline(f,dummy);
 for(int i=0;i<15625;i++){int v=i;for(int j=0;j<6;j++){badd[i][j]=v%5;v/=5;invb[i]+=g5[j]*((5-badd[i][j])%5);}}
 for(int i=0;i<62;i++){int s,w,wq,a,b,c,d,e;f>>s>>w>>wq>>a>>b>>c>>d>>e;int b1=0;for(int j=0;j<6;j++)b1+=g5[j]*((b>>(4*j))&15);D[s]={a,b1,c,d,e};K=add(K,D[s]);if(wt(s)==2)PP[ns[0]++]=s;else if(wt(s)==3)TT[ns[1]++]=s;}
 sort(PP,PP+ns[0]);sort(TT,TT+ns[1]);assert(ns[0]==20&&ns[1]==35);


struct X{int rid,optional,loss,ta;array<int,64> v;S sig;};vector<X> fixed;ifstream ex(argv[2]);X z{};while(ex>>z.rid>>z.optional>>z.loss>>z.ta){z.sig={};for(int s=0;s<64;s++){ex>>z.v[s];if(s!=0&&s!=3)for(int k=0;k<z.v[s];k++)z.sig=add(z.sig,D[s]);}fixed.push_back(z);}
S bias;for(int i=0;i<16;i++)bias=add(bias,neg(K));auto unpack=[](u64 id,int count){vector<int>v(count);for(int i=count;i--;id>>=6)v[i]=id&63;return v;};set<array<int,64>> native;long long hits=0;map<pair<int,int>,int>stats;for(int loss:{12,14,15,16,18,20})for(int p=0;2*p<=20-loss;p++){int t=20-loss-2*p,p0=p/2,t0=t/2;vector<M>A,B;gen(A,p0,t0,0,0,{});gen(B,p-p0,t-t0,0,0,{});unordered_map<u64,vector<u64>>m;for(auto a:A)m[code(a.v)].push_back(a.id);
 for(auto&f:fixed)if(f.loss==loss&&f.ta<=t){S target=add(bias,f.sig);for(auto b:B){auto it=m.find(code(add(target,neg(b.v))));if(it==m.end())continue;auto w=unpack(b.id,p-p0+t-t0);for(auto ia:it->second){auto v=unpack(ia,p0+t0);if(p0&&p>p0&&v[p0-1]>w[0])continue;if(t0&&t>t0&&v.back()>w[p-p0])continue;vector<int>e=v;e.insert(e.end(),w.begin(),w.end());int ta=0;for(int a:e)ta+=wt(a^3)==1;if(ta!=f.ta)continue;array<int,64>y{};for(int s=1;s<64;s++)if(s!=3)y[s]=16-f.v[s];for(int a:e)y[a]++;native.insert(y);hits++;stats[{f.rid,p}]++;}}}}
for(auto&[s,n]:stats)cerr<<s.first<<' '<<s.second<<' '<<n<<endl;cerr<<"all true fixed declarations "<<fixed.size()<<" marked matches "<<hits<<" distinct raw targets "<<native.size()<<endl;for(auto&v:native){for(int a:v)cout<<a<<' ';cout<<'\n';}}
