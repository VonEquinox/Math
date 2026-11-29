// Independent exhaustive all-labelled 5D 17/7 real-cut multigraph envelope.
// No solving or assumptions on noncuts: uses only actual cardinality and
// diagonal loss. 0..2 per edge is the f(4,7)=15 one-fold bound.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main(){
 vector<array<int,2>> E;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)E.push_back({i,j});
 vector<vector<int>> M;
 vector<int> cap;
 for(int s=1;s<64;s++){
  int n=__builtin_popcount((unsigned)s);
  if(n<3||n>5)continue;
  vector<int> q;
  for(int j=0;j<15;j++)if((s>>E[j][0]&1)&&(s>>E[j][1]&1))q.push_back(j);
  M.push_back(q);cap.push_back(n==3?4:n==4?6:10);
 }
 int top=1;for(int i=0;i<15;i++)top*=3;
 array<long long,15> ans{};
 for(int z=0;z<top;z++){
  array<unsigned char,15> a{};int c=0,x=z;
  for(int i=0;i<15;i++){a[i]=x%3;x/=3;c+=a[i];}
  if(c<4||c>14)continue;
  bool ok=true;
  for(int j=0;j<(int)M.size();j++){
   int n=0;for(int q:M[j])n+=a[q];
   if(n>cap[j]){ok=false;break;}
  }
  if(ok){cout<<z<<' '<<c<<'\n';ans[c]++;}
 }
 for(int i=4;i<=14;i++)cerr<<i<<' '<<ans[i]<<'\n';
}
