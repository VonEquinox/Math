#include <iostream>
#include <cstdint>
#include <vector>
#include <map>
#include <cassert>
#include <algorithm>
using namespace std;using B=uint32_t;
struct P{B up,dn,z;};P T[30][30][30];pair<int,int>K[30];B E[30];
int first(B u){return __builtin_ctz(u);}
B reach(B c,int a){B v=1u<<a,t=0;while(v!=t){t=v;for(B q=c;q;q&=q-1)if(E[first(q)]&v)v|=E[first(q)];}return v;}
bool pure(B q){for(B u=q;u;u&=u-1){int j=first(u);if(!(reach(q^(1u<<j),K[j].first)>>K[j].second&1))return false;}return true;}
int main(){
 for(int i=0;i<30;i++){auto&[a,b]=K[i];cin>>a>>b;E[i]=1u<<a|1u<<b;}
 int n;cin>>n;assert(n==4060);while(n--){int a,b,c;cin>>a>>b>>c;auto& v=T[a][b][c];cin>>v.up>>v.dn>>v.z;}
 long long all=0,rank3=0,purerank3=0,sm=0,psm=0;map<vector<int>,int>A;
 for(B q=255;q<(1u<<30);){
  ++all;int J[8],m=0;for(B v=q;v;v&=v-1)J[m++]=first(v);assert(m==8);
  auto p=T[J[0]][J[1]][J[2]];bool plane=(p.z&q)==q;
  if(plane){++rank3;if(pure(q)){++purerank3;cout<<q<<" 0\n";}}
  else{
   vector<B>F; bool ok=true;
   for(int a=0;a<6&&ok;a++)for(int b=a+1;b<7&&ok;b++)for(int c=b+1;c<8;c++){
    auto r=T[J[a]][J[b]][J[c]];if((r.up&q)&&(r.dn&q))continue;
    B z=r.z&q;if(first(z)!=J[a]||first(z&(z-1))!=J[b])continue;
    z&=z-1;z&=z-1;if(first(z)!=J[c])continue;
    F.push_back(r.z&q);if(F.size()>6){ok=false;break;}
   }
   if(ok){++sm;assert(F.size()==6);if(pure(q)){++psm;vector<int> Z;for(B z:F)Z.push_back(__builtin_popcount(z));sort(Z.begin(),Z.end());++A[Z];cout<<q<<" "<<F.size();for(B f:F)cout<<" "<<f;cout<<"\n";}}
  }
  B v=q&(-q),w=q+v;q=w|(((w^q)>>2)/v);
 }
 cerr<<"exact choose8 hulls "<<all<<" plane "<<rank3<<" pure plane "<<purerank3<<" 3D <=6 facets "<<sm<<" pure 6 "<<psm<<" types ";for(auto&[x,y]:A){for(int z:x)cerr<<z;cerr<<":"<<y<<" ";}cerr<<"\n";
}
