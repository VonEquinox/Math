#define main unused_q16_n16
#include "t11_66_n16.cpp"
#undef main
struct X{int a,b;B m;};
B upper[30],lower[30];
using G6=array<int,6>;
const int M=18;
const int im[18][3]={
 {0,2,-1},{0,3,-1},{0,4,-1},{1,2,-1},{1,3,-1},{1,4,-1},
 {5,7,-1},{5,8,-1},{5,9,-1},{6,7,-1},{6,8,-1},{6,9,-1},
 {0,7,10},{0,8,10},{0,9,10},{1,7,10},{1,8,10},{1,9,10}
};
int main(int argc,char**argv){
 for(auto&q:rr)cin>>q;for(auto&q:touch)cin>>q;
 for(int i=1;i<65536;i++){int b=i&-i;raw[i]=raw[i^b]|rr[__builtin_ctz(b)];}
 int c;cin>>c;while(c--){B a,b;cin>>a>>b;C.emplace_back(a,b);C.emplace_back(b,a);}
 for(int i=0;i<30;i++)cin>>lower[i]>>upper[i];
 int n;cin>>n;int maxit=argc>1?stoi(argv[1]):n;
 vector<X>xp;for(int a=0;a<M;a++)for(int b=0;b<M;b++)if(a!=b)xp.push_back({a,b,(1u<<a)|(1u<<b)});
 const int N=xp.size();
 bool G[306][306];
 long long sets=0,g6=0,maycover=0,split=0,layouts=0,pass0=0,alive=0;
 B full=(1u<<M)-1;
 for(int id=0;id<n&&id<maxit;id++){
  array<B,M>T;for(auto&q:T)cin>>q;
  vector<vector<int>> adj(N);for (auto &row:G) fill(begin(row),end(row),false);
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
   auto A=xp[i],B0=xp[j];if(A.m&B0.m)continue;
   B a=T[A.a],b=T[A.b],c=T[B0.a],d=T[B0.b];
   if(!a||!b||!c||!d||square(a,b,c,d)){adj[i].push_back(j);G[i][j]=true;}
  }
  std::map<B,vector<G6>> s;
  for(int i=0;i<N;i++)for(int j:adj[i])for(int k:adj[j])if(G[i][k]){
   auto a=xp[i],b=xp[j],c=xp[k];auto m=a.m|b.m|c.m;
   s[m].push_back({a.a,b.a,c.a,a.b,b.b,c.b});
  }
  g6+=s.size();++sets;
  std::map<B,B>s5;
  for(auto&[m,v]:s){
   B F=0;
   for(int j=0;j<30;j++){
    B q=0;
    for(B w=m;w;w&=w-1){
     B a=T[__builtin_ctz(w)];
     if((a&upper[j])==a)q|=a;
    }
    if((q&lower[j])==lower[j])F|=1u<<j;
   }
   if(__builtin_popcount(F)>=5)s5[m]=F;
  }
  maycover+=s5.size();
  for(auto &[a,fa]:s5)for(auto&[b,fb]:s5){
   if(a&b)continue;
   if(__builtin_popcount(fa|fb)<11)continue;
   B c=full^a^b;auto it=s.find(c);if(it==s.end())continue;
   ++split;
   for(auto&g:s[a])for(auto&u:s[b])for(auto lv:it->second){
    // Long columns are associated with the 3 old B-majority sources;
    // actual column relabeling can leave their order arbitrary.
    array<int,3>p={0,1,2};
    do{
     int J[M];
     for(int i=0;i<6;i++)J[i]=g[i],J[6+i]=u[i];for(int k=0;k<3;k++)J[12+k]=lv[p[k]],J[15+k]=lv[3+p[k]];
     ++layouts;
     B R[11];for(auto&x:R)x=~B(0);
     for(int i=0;i<M;i++)if(T[J[i]])for(int x:im[i])if(x>=0)R[x]&=raw[T[J[i]]];
     bool ok=true;
     for(int i=0;i<M;i++)if(T[J[i]]){
      B m=0;for(int x:im[i])if(x>=0)m|=R[x];
      if((m&raw[T[J[i]]])!=raw[T[J[i]]]){ok=false;break;}
     }
     if(!ok)continue;
     ++pass0;
     if(__builtin_popcount(TT(R[10]))<11)continue;
     ++alive;
     cout<<id<<" "<<fa<<" "<<fb<<" ";
     for(int k=0;k<M;k++)cout<<T[J[k]]<<" ";
     for(B z:R)cout<<z<<" ";
     cout<<"\n";
    }while(next_permutation(p.begin(),p.end()));
   }
  }
  if(id%10000==0)cerr<<"q16 18 budgets "<<sets<<" g6="<<g6<<" five="<<maycover<<" splits="<<split<<" literal="<<pass0<<" true="<<alive<<"\n";
 }
 cerr<<"q16 18 DONE "<<sets<<" g6="<<g6<<" five="<<maycover<<" splits="<<split<<" align="<<layouts<<" literal="<<pass0<<" true="<<alive<<"\n";
}
