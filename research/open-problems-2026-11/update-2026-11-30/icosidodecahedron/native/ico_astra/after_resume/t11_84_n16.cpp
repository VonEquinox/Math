#define main unused_original_66
#include "t11_66_n16.cpp"
#undef main
struct Pair{int a,b;B m;};
int main(){
 for(auto &q:rr)cin>>q;for(auto&q:touch)cin>>q;
 for(int i=1;i<65536;i++){int b=i&(-i);raw[i]=raw[i^b]|rr[__builtin_ctz(b)];}
 int n;cin>>n;while(n--){B a,b;cin>>a>>b;C.emplace_back(a,b);C.emplace_back(b,a);}
 cin>>n;
 vector<Pair>V;for(int i=0;i<16;i++)for(int j=0;j<16;j++)if(i!=j)V.push_back({i,j,(1u<<i)|(1u<<j)});
 const int N=V.size();long long l24=0,pc0=0,sh=0,term=0,good=0;
 const int ix[16][3]={
  {0,2,-1},{0,3,-1},{0,4,-1},{0,5,-1},{1,2,-1},{1,3,-1},{1,4,-1},{1,5,-1},
  {6,8,-1},{6,9,-1},{7,8,-1},{7,9,-1},
  {0,6,10},{0,7,10},{1,6,10},{1,7,10}
 };
 for(int it=0;it<n;it++){
  array<B,16>T;for(B &u:T)cin>>u;
  vector<vector<int>>E(N);
  vector<vector<bool>>G(N,vector<bool>(N));
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
   auto a=V[i],b=V[j];
   if(a.m&b.m)continue;
   if(square(T[a.a],T[a.b],T[b.a],T[b.b]))G[i][j]=true,E[i].push_back(j);
  }
  map<B,vector<array<int,4>>> H,S;
  for(int i=0;i<N;i++)for(int j:E[i]){
   auto a=V[i],b=V[j];
   S[a.m|b.m].push_back({a.a,b.a,a.b,b.b});
   for(int k:E[j])if(G[i][k])for(int l:E[k])if(G[i][l]&&G[j][l]){
    B m=V[i].m|V[j].m|V[k].m|V[l].m;H[m].push_back({i,j,k,l});++l24;
   }
  }
  pc0+=!H.empty();
  for(auto &[m,q]:H){
   B other=65535^m;
   for(auto &[s,v]:S)if((s&other)==s){
    B z=other^s;
    auto seek=S.find(z);
    if(seek==S.end())continue;
    for(auto o:q)for(auto a:v)for(auto b:seek->second){
     ++term;array<int,16>J;for(int k=0;k<4;k++){J[k]=V[o[k]].a;J[k+4]=V[o[k]].b;J[k+8]=a[k];J[k+12]=b[k];}
     // S adjacency sorts its two columns by slot identifiers.
     // Long's two columns may be permuted independently relative to the
     // sign-two old small group, so allow both.
     for(int t=0;t<2;t++){
      if(t){swap(J[12],J[13]);swap(J[14],J[15]);}
      B R[11];for(auto&x:R)x=~B(0);
      for(int k=0;k<16;k++)for(int j:ix[k])if(j>=0)R[j]&=raw[T[J[k]]];
      bool ok=true;
      for(int k=0;k<16;k++){
       B a=0;for(int j:ix[k])if(j>=0)a|=R[j];
       if((a&raw[T[J[k]]])!=raw[T[J[k]]]){ok=false;break;}
      }
      if(ok){++good;cout<<it;for(int j:J)cout<<" "<<T[j];cout<<"\n";}
     }
    }
   }
  }
 }
 cerr<<"portfolios "<<n<<" 2x4 layout "<<l24<<" portfolios containing "<<pc0<<" aligned squares "<<term<<" literal survivors "<<good<<"\n";
}
