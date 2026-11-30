#include<bits/stdc++.h>
using namespace std;
struct Block{int type,sh,m;array<vector<int>,256> lo,hi;};
int n,d,g;vector<Block>B;vector<pair<int,int>>L;long long raw=0,pass=0;unordered_set<string>Ok,Out;
vector<int> comps(int type,int m,int sh,int dims){
 vector<int> out;
 while(m){
  int x=__builtin_ctz(m);deque<int>Q{x};int v=1<<x;m^=v;
  while(!Q.empty()){
   int i=Q.front();Q.pop_front();
   for(int j=0;j<dims;j++){
    int k=i^(1<<j);
    if((m>>k)&1){v|=1<<k;m^=1<<k;Q.push_back(k);}
   }
  }
  out.push_back((type<<9)|(sh<<8)|v);
 }
 return out;
}
string pack(vector<int>Q){
 sort(Q.begin(),Q.end());string s;
 for(int a:Q){s.push_back(char(a&255));s.push_back(char((a>>8)&255));}
 return s;
}
void leaf(){
 ++raw;
 vector<int>q;
 for(auto&Z:B)q.insert(q.end(),Z.lo[Z.m].begin(),Z.lo[Z.m].end());
 if(!Ok.count(pack(q)))return;
 ++pass;q.clear();
 for(auto&Z:B)q.insert(q.end(),Z.hi[Z.m].begin(),Z.hi[Z.m].end());
 Out.insert(pack(q));
}
void dfs(int i,int k){
 if(!k){leaf();return;}
 for(;i<=n-k;i++){auto [j,v]=L[i];B[j].m^=1<<v;dfs(i+1,k-1);B[j].m^=1<<v;}
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 cin>>n>>d>>g;B.resize(g);L.resize(n);
 for(auto&[t,sh,m,lo,hi]:B){cin>>t>>sh>>m;
  for(int h=m;;h=(h-1)&m){
   hi[h]=comps(t,h,sh,3);
   auto a=comps(t&3,h&15,sh,2),b=comps(t&3,h>>4,sh,2);
   a.insert(a.end(),b.begin(),b.end());lo[h]=a;
   if(!h)break;
  }
 }
 for(auto&[j,v]:L){cin>>j>>v;assert((B[j].m>>v)&1);}
 int s;cin>>s;
 for(int j=0;j<s;j++){
  int l;cin>>l;vector<int>q(l);
  for(auto&x:q)cin>>x;
  Ok.insert(pack(q));
 }
 dfs(0,d);
 cerr<<"literal omission sets "<<raw<<", projected retained "<<pass<<", unique three-bank profiles "<<Out.size()<<"\n";
 vector<string>out(Out.begin(),Out.end());sort(out.begin(),out.end());
 for(auto&s:out){for(int i=0;i<(int)s.size();i+=2){if(i)cout<<" ";cout<<((unsigned char)s[i]+256* (unsigned char)s[i+1]);}cout<<"\n";}
}

