/* Verify a refined cover budget by monotone integer multicover branching. */
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <vector>
#include <unordered_set>
#include <cstddef>
using ull=uint64_t;
int NR,NC,K,W;
using BM=std::vector<ull>;
using ivec=std::vector<int>;
struct State{
  BM a,b;
  int k;
  bool operator==(const State&o)const{return k==o.k&&a==o.a&&b==o.b;}
};
struct SH{
  size_t operator()(const State&s)const{
   size_t z=1917103+s.k;
   for(ull x:s.a)z=(z^(x+771593ull))*21199ull;
   for(ull x:s.b)z=(z^(x+1743433ull))*21211ull;
   return z;
  }
};
std::unordered_set<State,SH> old;
std::vector<BM> hit,neigh,upward;
std::vector<ivec> choices;
std::vector<int> demand; BM universe;
uint64_t nodes=0,rejects1=0,rejects2=0,leaves=0;
using steadtm=std::chrono::steady_clock;
steadtm::time_point deadline;
ivec answer;
bool timeout_flag=false;
int first(const BM&b){for(int i=0;i<W;++i)if(b[i])return i*64+__builtin_ctzll(b[i]);return NC;}
void opr(BM&a,const BM&b){for(int i=0;i<W;++i)a[i]|=b[i];}
void and_not(BM&a,const BM&b){for(int i=0;i<W;++i)a[i]&=~b[i];}
void intersect(BM&a,const BM&b){for(int i=0;i<W;++i)a[i]&=b[i];}
bool sub(const BM&a,const BM&b){for(int i=0;i<W;++i)if(a[i]&~b[i])return false;return true;}
bool any(const BM&a){return first(a)<NC;}
void setb(BM&a,int i){a[i/64]|=1ull<<(i%64);}
void clrb(BM&a,int i){a[i/64]&=~(1ull<<(i%64));}
int countb(const BM&a){int ans=0;for(ull x:a)ans+=__builtin_popcountll(x);return ans;}
void eliminate(State&s){
 // Cover A implies cover C whenever candidate(A)⊂candidate(C).
 BM kn=s.b;
 while(any(kn)){int i=first(kn);clrb(kn,i);and_not(s.a,upward[i]);}
 kn=s.a;
 while(any(kn)){int i=first(kn);clrb(kn,i);and_not(s.a,upward[i]);and_not(kn,upward[i]);}
}
bool packing(const State&s,int kind){
 BM a=s.a,b=s.b;int c=0;
 while(any(a)||any(b)){
   int i=first(a),j=first(b);
   bool take_b=kind==0?(j<NC):kind==1?(i>=NC):(j<=i);
   if(take_b){intersect(a,neigh[j]);intersect(b,neigh[j]);c+=2;}
   else{intersect(a,neigh[i]);intersect(b,neigh[i]);++c;}
   if(c>s.k)return true;
 }
 return false;
}
bool dfs(State s){
 ++nodes;
 if((nodes&((1u<<16)-1u))==0u){
   if(steadtm::now()>deadline){timeout_flag=true;return false;}
   if((nodes&((1u<<20)-1u))==0u)std::cerr<<"nodes "<<nodes<<" memo "<<old.size()<<"\n";
 }
 if(!any(s.a)&&!any(s.b)){++leaves;return true;}
 if(s.k<(any(s.b)?2:1)){++rejects1;return false;}
 if(packing(s,0)||packing(s,1)||packing(s,2)){++rejects2;return false;}
 if(old.find(s)!=old.end())return false;
 int p=std::min(first(s.a),first(s.b));
 BM todo=s.a;opr(todo,s.b);
 struct alt{BM h;int n,j;};
 std::vector<alt> ways;
 for(int q:choices[p]){
   BM h=hit[q];intersect(h,todo);
   int n=countb(h);
   ways.push_back({std::move(h),n,q});
 }
 std::sort(ways.begin(),ways.end(),[](const alt&u,const alt&v){return u.n>v.n;});
 for(int i=0;i<int(ways.size());++i){
    const auto&[h,n,q]=ways[i];
    bool dom=false;for(int j=0;j<i;++j)if(sub(h,ways[j].h)){dom=true;break;}
    if(dom)continue;
    State t=s;--t.k;
    BM from=s.b;intersect(from,h);and_not(t.a,h);opr(t.a,from);and_not(t.b,h);
    // Dropping constraints is justified but optional; enabled for depth-2 onward.
    if(t.k<=K-2)eliminate(t);
    if(dfs(std::move(t))){answer.push_back(q);return true;}
    if(timeout_flag)return false;
 }
 if(old.size()>=90000)old.clear();
 old.insert(std::move(s));
 return false;
}
int main(int argc,char**argv){
 if(!(std::cin>>NR>>NC>>K)){std::cerr<<"bad input\n"; return 2;}
 W=(NC+63)/64;
 BM z(W,0);
 choices.resize(NC);demand.resize(NC);
 hit.resize(NR,z);neigh.resize(NC,z);upward.resize(NC,z);
 int CW=(NR+63)/64;
 std::vector<BM> unionbits(NC,BM(CW));
 for(int i=0;i<NC;++i){
   int m; std::cin>>demand[i]>>m; choices[i].resize(m);
   for(int&j:choices[i]){
      std::cin>>j;assert(0<=j&&j<NR);
      setb(hit[j],i);setb(unionbits[i],j);
   }
   assert(demand[i]==1||demand[i]==2);
 }
 for(int i=0;i<NC;++i)for(int j=0;j<NC;++j)if(i!=j){
   bool x=false,y=true;
   for(int k=0;k<CW;++k){x |= (unionbits[i][k]&unionbits[j][k])!=0; y &= (unionbits[i][k]&~unionbits[j][k])==0;}
   if(!x)setb(neigh[i],j);
   if(y)setb(upward[i],j);
 }
 State s{z,z,K};
 for(int i=0;i<NC;++i)setb(demand[i]==1?s.a:s.b,i);
 deadline=steadtm::now()+std::chrono::seconds(argc>1?std::stoi(argv[1]):120);
 bool sat=dfs(s);
 if(sat){
   for(int i=0;i<NC;++i){int c=0;for(int j:answer)if(hit[j][i/64]>>(i%64)&1ull)++c;assert(c>=demand[i]);}
   std::cout<<"SAT";for(int j:answer)std::cout<<" "<<j;
 }else std::cout<<(timeout_flag?"unknown":"UNSAT");
 std::cout<<" nodes "<<nodes<<" depthfail "<<rejects1<<" packfail "<<rejects2<<"\n";
}
