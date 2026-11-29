#define main unused_anchors19
#include "t11_q16_anchors19.cpp"
#undef main
#include "t11_active_exact.hpp"
int main(){
 setup();
 marks=read();int n;cin>>n;v.resize(n);
 for(int i=0;i<n;i++){v[i]=read();assert(pc(v[i]&marks)<=1);for(int j=0;j<84;j++)if(v[i]>>j&1)E[j].push_back(i);}
 B S[30];for(B &m:S)cin>>m;
 int N;cin>>N;long long f0=0,a0=0,k0=0,k1=0;Q full=(Q(1)<<84)-1;
 for(int i=0;i<N;i++){
  B d,f;cin>>d>>f;Q m=read();
  assert(!(d&f)&&__builtin_popcount(d)==3&&__builtin_popcount(f)==8);
  int K[3],p=0;for(B q=d;q;q&=q-1)K[p++]=__builtin_ctz(q);
  B modes=0;
  for(int j=0;j<3;j++){
   int u=K[j],v=K[(j+1)%3],w=K[(j+2)%3];
   if(!possible_flow(f,u))continue;
   ++f0;
   if(!active(S[v]&S[w],f|(1u<<u))||!active(S[u],f|(1u<<v)|(1u<<w)))continue;
   ++a0;modes|=1u<<u;
  }
  if(!modes)continue; ++k0;
  if(!go(full&~m,8))continue;
  cout<<i<<" "<<modes<<"\n";++k1;
 }
 cerr<<"true q16 known short eight + three anchors, necessary coflow "<<f0<<" smaller exact "<<a0<<" nonzero mode states "<<k0<<" long cover requires <=8 left states "<<k1<<" DFS "<<calls<<"\n";
}
