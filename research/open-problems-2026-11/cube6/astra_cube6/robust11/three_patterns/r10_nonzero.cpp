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
 mt19937 rng(argc>3?atoi(argv[3]):1);shuffle(PP,PP+ns[0],rng);shuffle(TT,TT+ns[1],rng);int R=atoi(argv[2]);std::vector<S>EX;{ifstream ff(argv[4]);int v,m;while(ff>>v>>m){S z;for(int s=1;s<64;s++)if(s!=3){int x;ff>>x;for(int j=0;j<x;j++)z=add(z,D[s]);}assert(v==EX.size());EX.push_back(z);}}int seen[60]={};constexpr int limit=6;S KT[60];S cur;
 for(int k=0;k<60;k++){KT[k]=neg(cur);cur=add(cur,K);}
 for(int p=0;p*2<=R-2;p++){memset(seen,0,sizeof(seen));int t=R-2-2*p, p0=p/2,t0=t/2;if(p%2&&t%2)t0++;vector<M>A,B;gen(A,p0,t0,0,0,{});gen(B,p-p0,t-t0,0,0,{});if(A.size()>B.size())swap(A,B);
 unordered_multimap<u64,u64> ca;ca.reserve(A.size()*2);for(auto x:A)ca.emplace(code(x.v),x.id);
 for(int ex=0;ex<EX.size();ex++)for(int k:{2,14,26,38,50})if((145*k+R)%60==0){seen[k]=0;
  auto target=add(KT[k],EX[ex]);
  for(auto y:B){u64 key=code(add(target,neg(y.v)));auto rg=ca.equal_range(key);for(auto it=rg.first;it!=rg.second;it++){
    if(seen[k]++<limit){vector<int>E;for(auto id:{it->second,(u64)y.id})while(id){E.push_back(id&63);id>>=6;}sort(E.begin(),E.end());cout<<"POS "<<k<<" "<<ex<<" "<<p<<" "<<t;for(int v:E)cout<<" "<<v;cout<<"\n";}
    if(seen[k]>=limit)break;
   }if(seen[k]>=limit)break;
  }
 }
 cerr<<"p "<<p<<" t "<<t<<" split "<<A.size()<<" "<<B.size()<<endl;
 }
 for(int k=0;k<60;k++)if((145*k+R)%60==0)cerr<<"k "<<k<<" signed targets (dup/truncated possible) "<<seen[k]<<endl;
}
