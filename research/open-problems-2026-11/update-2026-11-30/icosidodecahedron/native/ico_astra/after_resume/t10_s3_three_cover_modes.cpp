#define main unused_raw_domains
#include "t10_s3_three_raw_domains.cpp"
#undef main
U Any=0,Bat[32],Bfit[30];
unordered_map<B,array<B,30>> Dms;
const array<B,30>& domain(B m){
 auto it=Dms.find(m);if(it!=Dms.end())return it->second;
 array<B,30> p;
 for(int j=0;j<30;j++){B r=restrictm(SR[j],m);p[j]=active(r,m)?r:0;}
 return Dms.emplace(m,p).first->second;
}
U fit(const Chart&c,const array<B,3>&a){
 array<array<B,30>,3> d;if(c.z&&__builtin_popcount(compat(a[0]|a[1]|a[2])&~(a[0]|a[1]|a[2]))<2)return 0;
 for(int h=0;h<3;h++)d[h]=domain(a[h]);
 U p=Any;
 for(int i=0;i<3;i++){
  int x=axes[i][0],y=axes[i][1],k=__builtin_popcount(a[i]),low=k==5?4:k;
  auto q=domain(a[x]|a[y]);
  U b=0;
  for(auto v:c.P[i]){
   if(v.n<low)continue;
   U r=p;
   for(B w=a[i];w&&r;w&=w-1){
    int j=__builtin_ctz(w);
    int o=bool(d[x][j])+2*bool(d[y][j])+4*bool(q[j]),p0=0;
    for(int e=o;e;e=(e-1)&o)if(v.m>>e&1)p0|=e;
    if(!p0){r=0;break;}
    B raw=((p0&1)?d[x][j]:0)|((p0&2)?d[y][j]:0)|((p0&4)?q[j]:0);
    B missing=SR[j]&~raw;
    if(missing){r&=Bfit[j];for(B l=missing;l;l&=l-1)r&=Bat[__builtin_ctz(l)];}
   }
   b|=r;
  }
  p&=b;
  if(!p)return 0;
 }
 return p;
}
int main(){
 setup();
 for(int i=0;i<30;i++)for(int j=0;j<32;j++){
  if(AA[i][j]>0)PR[i]|=1u<<j;
  if(AA[i][j]<0)NR[i]|=1u<<j;
 }
 for(B&r:SR)cin>>r;
 int n;cin>>n;assert(n<=64);
 for(int i=0;i<n;i++){
  B r;cin>>r;U b=1ull<<i;Any|=b;
  for(B u=r;u;u&=u-1)Bat[__builtin_ctz(u)]|=b;
  for(int j=0;j<30;j++)if((r&SR[j])==r)Bfit[j]|=b;
 }
 int z;cin>>z;C.resize(z);
 map<int,int>M;
 for(auto &c:C){cin>>c.id;M[c.id]=&c-&C[0];for(int&r:c.a)cin>>r;for(int&r:c.b)cin>>r;cin>>c.z;for(auto &l:c.P){int n;cin>>n;l.resize(n);for(auto &m:l)cin>>m.n>>m.m;}}
 cin>>z;long long passed=0;
 for(int t=0;t<z;t++){
  int id;array<B,3>a;cin>>id;for(B &w:a)cin>>w;
  C0[id]++;
  U q=fit(C[M.at(id)],a);if(!q)continue;
  C1[id]++;passed++;
  cout<<id<<" "<<a[0]<<" "<<a[1]<<" "<<a[2]<<" "<<q<<"\n";
 }
 int nleft=0;for(auto&c:C){cerr<<c.id<<" live raw rooted "<<C1[c.id]<<"/"<<C0[c.id]<<"\n";nleft+=C1[c.id]>0;}
 cerr<<"necessary all positive native raw routed with true b "<<passed<<" of "<<z<<" profiles alive "<<nleft<<" domain "<<Dms.size()<<"\n";
}
