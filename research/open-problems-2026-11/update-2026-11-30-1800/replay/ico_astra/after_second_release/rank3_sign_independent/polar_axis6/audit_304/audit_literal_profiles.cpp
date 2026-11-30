#include<bits/stdc++.h>
using namespace std;
int pc(unsigned m){return __builtin_popcount(m);}
struct Block{int type,s,full;vector<uint16_t> comp[256];};
int main(int argc,char**argv){
 assert(argc==3);ifstream f(argv[1]);assert(f);
 int d=3,K=11,N;f>>N;assert(N==38);vector<int>C(N);for(int &m:C)f>>m;
 array<int,3>P,Q;
 int B=0;for(int i=0;i<d;i++){f>>P[i]>>Q[i];B|=(1<<P[i])|(1<<Q[i]);}
 assert(pc(B)==6);
 vector<Block>A;map<tuple<int,int,int>,int> ids;
 vector<pair<int,int>> ct;
 for(int c:C){
  int t=0,role=0,sh=(pc(c)<=3);
  for(int i=0;i<d;i++){
   int p=bool(c>>P[i]&1),q=bool(c>>Q[i]&1);assert(!(p&&q));if(p||q)t|=1<<i;if(q)role|=1<<i;
  }
  auto [it,b]=ids.try_emplace({c&~B,t,sh},A.size());
  if(b){Block u;u.type=t;u.s=sh;u.full=0;A.push_back(move(u));}
  auto &u=A[it->second];assert(!(u.full>>role&1));u.full|=1<<role;
  ct.push_back({it->second,role});
 }
 for(auto&u:A){
  int expected=0;for(int i=0;i<8;i++)if((i&~u.type)==0)expected|=1<<i;assert(expected==u.full);
  for(int m=u.full;;m=(m-1)&u.full){
   int left=m;
   while(left){
    int w=0, newset=left&(-left);
    for(;newset;){
     w|=newset;left&=~newset;int z=newset;newset=0;
     while(z){int x=__builtin_ctz(z);z&=z-1;for(int i=0;i<d;i++){int y=x^(1<<i);if(left>>y&1)newset|=1<<y;}}
    }
    u.comp[m].push_back((u.type<<9)|(u.s<<8)|w);
   }
   if(!m)break;
  }
 }
 vector<int> now;for(auto &u:A)now.push_back(u.full);
 unordered_set<string> all,good;all.reserve(500000);good.reserve(350000);
 vector<uint16_t>s;long long leaves=0;long long maxcomp=0;
 auto exact=[&](){
  ++leaves;s.clear();int sz=0;
  for(int j=0;j<(int)A.size();j++){auto &w=A[j].comp[now[j]];s.insert(s.end(),w.begin(),w.end());sz+=pc(now[j]);}
  assert(sz==32);sort(s.begin(),s.end());maxcomp=max(maxcomp,(long long)s.size());
  string z;z.resize(2*s.size());
  for(int t=0;t<(int)s.size();t++){z[2*t]=(s[t]>>8)&255;z[2*t+1]=s[t]&255;}
  if(!all.insert(z).second)return;
  int shorts=0,ncube=0;int hits[3][2]{},sq[3][3]{};
  for(int a:s){
   int t=a>>9, m=a&255, h=(a>>8)&1;if(h)shorts+=pc(m);
   if(m==255)ncube++;
   for(int x=0;x<8;x++)if(m>>x&1){
    for(int p=0;p<3;p++)if(t>>p&1)++hits[p][(x>>p)&1];
    for(int p=0;p<3;p++)for(int q=p+1;q<3;q++)if((t>>p&1)&&(t>>q&1)&&!(x>>p&1)&&!(x>>q&1)){
     if((m>>(x^(1<<p))&1)&&(m>>(x^(1<<q))&1)&&(m>>(x^(1<<p)^(1<<q))&1))++sq[p][q];
    }
   }
  }
  if(shorts<4||ncube>1)return;
  for(int p=0;p<3;p++){if(min(hits[p][0],hits[p][1])<2||hits[p][0]+hits[p][1]>24)return;
   for(int q=p+1;q<3;q++)if(sq[p][q]>4)return;}
  good.insert(move(z));
 };
 auto rec=[&](auto&&self,int i,int left)->void{
  if(!left){exact();return;}
  for(int k=i;k<=N-left;k++){
   auto [j,r]=ct[k];now[j]^=1<<r;self(self,k+1,left-1);now[j]^=1<<r;
  }
 };
 rec(rec,0,6);
 vector<string> v(good.begin(),good.end());sort(v.begin(),v.end());ofstream h(argv[2],ios::binary);
 for(auto &s:v){uint8_t n=s.size();h.write((char*)&n,1);h.write(s.data(),s.size());}
 cout<<"literal6 "<<leaves<<" blocks "<<A.size()<<" maxcomp "<<maxcomp<<" profiles "<<all.size()<<" pass "<<good.size()<<"\n";
}
