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
 mt19937 rng(argc>3?atoi(argv[3]):1);shuffle(PP,PP+ns[0],rng);shuffle(TT,TT+ns[1],rng);int R=atoi(argv[2]);std::vector<S>EX;{ifstream ff(argv[4]);int v,m;while(ff>>v>>m){S z;for(int s=1;s<64;s++)if(s!=3){int x;ff>>x;for(int j=0;j<x;j++)z=add(z,D[s]);}assert(v==EX.size());EX.push_back(z);}}
 S base;for(int i=0;i<26;i++)base=add(base,neg(K));long long all=0,branches=0;for(int p=0;p<=4;p++){
 int t=8-2*p,p0=p/2,t0=t/2;vector<M>A,B;gen(A,p0,t0,0,0,{});gen(B,p-p0,t-t0,0,0,{});if(A.size()>B.size())swap(A,B);
 unordered_set<u64> ca;for(auto z:A)ca.insert(code(z.v));long long hit=0;for(auto ex:EX){S target=add(base,ex);branches++;for(auto v:B)hit+=ca.count(code(add(target,neg(v.v))));}all+=hit;cout<<"h 1 p "<<p<<" t "<<t<<" left "<<A.size()<<" right "<<B.size()<<" hits "<<hit<<endl;}
 assert(branches==95 && all==0);cout<<"PASS h1 signed necessary quotient obstructs all 19 layouts, 5 mark totals: 0 matches"<<endl;return 0;}
