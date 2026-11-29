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
  if(go(full&~m,8)){++k1;cout<<i<<" 0\\n";}
 }
 cerr<<"true q16 known short eight + three anchors, necessary coflow "<<f0<<" smaller exact "<<a0<<" nonzero mode states "<<k0<<" long cover requires <=8 left states "<<k1<<" DFS "<<calls<<"\n";
}
