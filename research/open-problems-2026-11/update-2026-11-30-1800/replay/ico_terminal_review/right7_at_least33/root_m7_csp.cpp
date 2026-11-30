#include <bits/stdc++.h>
using namespace std;
using W=uint32_t;
constexpr W ALL=~W(0);
int cnt(W x){return __builtin_popcount(x);}
int bit(W x){return __builtin_ctz(x);}
struct Solver {
 vector<W> native, viable;
 vector<int> code[32];
 W natPent=0,shorts=0,assignedNative=0,assignedImg=0,PentCap=0,triCap=0;
 int imgs[32]; int back[32]; int pairsNative[32][32]{},pairsCand[32][32]{}, degrees[32]{};
 long long nodes=0,cap=1500000;
 bool hit=false;
 Solver(vector<W> n,W p,vector<W> v,W s):native(n),viable(v),natPent(p),shorts(s){
  fill(imgs,imgs+32,-1);fill(back,back+32,-1);
  for(W a:native)for(W x=a;x;x&=x-1)for(W y=a;y;y&=y-1)pairsNative[bit(x)][bit(y)]++;
  for(int i=0;i<(int)viable.size();i++){
   W a=viable[i];
   for(W x=a;x;x&=x-1){int j=bit(x); code[j].push_back(i);degrees[j]++;for(W y=a;y;y&=y-1)pairsCand[j][bit(y)]++;}
  }
  for(int i=0;i<32;i++){
   if(degrees[i]>=5)PentCap|=W(1)<<i;
   if(degrees[i]>=3)triCap|=W(1)<<i;
  }
 }
 W image(W x){W r=0;for(x&=assignedNative;x;x&=x-1)r|=W(1)<<imgs[bit(x)];return r;}
 W dom(int j,W d){
  d &= ((natPent>>j&1)?PentCap:triCap) & ~assignedImg;
  for(W x=d;x;x&=x-1){int z=bit(x);for(W y=assignedNative;y;y&=y-1){int h=bit(y);if(pairsCand[z][imgs[h]]<pairsNative[j][h]){d&=~(W(1)<<z);break;}}}
  return d;
 }
 bool dfs(int shPent){
  if(++nodes>cap){hit=true;return false;}
  if(shPent+min(cnt(natPent&~assignedNative),cnt(shorts&PentCap&~assignedImg))<4)return false;
  if(assignedNative==ALL)return true;
  int ix=-1,best=INT_MAX;vector<W> opts;
  // All already mapped native hyperedges are known valid: validated below before recursion.
  for(int j=0;j<30;j++){
   W z=native[j],left=z&~assignedNative;if(!left)continue;
   W fixed=image(z), work=assignedImg^fixed;
   vector<W> cur;
   auto consider=[&](W a){if((a&fixed)==fixed&&!(a&work))cur.push_back(a);};
   if(fixed){int t=bit(fixed);for(W x=fixed;x;x&=x-1)if(code[bit(x)].size()<code[t].size())t=bit(x); for(int i:code[t])consider(viable[i]);}
   else {for(W a:viable)consider(a);}
   if(cur.empty())return false;
   int rem=cnt(left);
   int cost=cur.size()*(rem==1?1:rem==2?2:rem==3?6:24);
   if(cost<best){best=cost;ix=j;opts=move(cur);}
  }
  if(ix<0)throw 1;
  W chosen=native[ix], fixed=image(chosen);
  W left=chosen&~assignedNative;
  for(W a:opts){
   W av=a^fixed;
   if(cnt((av&PentCap))<cnt(left&natPent))continue;
   if(extend(shPent,left,av))return true;
   if(hit)return false;
  }
  return false;
 }
 bool extend(int shPent,W left,W av) {
  if(!left){
   for(W z:native)if((z&assignedNative)==z&&!binary_search(viable.begin(),viable.end(),image(z)))return false;
   return dfs(shPent);
  }
  auto j=bit(left);W ob=dom(j,av);
  for(W w=left;w;w&=w-1){int k=bit(w);W ww=dom(k,av);if(cnt(ww)<cnt(ob)){j=k;ob=ww;}}
  W jt=W(1)<<j;
  for(W w=ob;w;w&=w-1){int q=bit(w);W qb=W(1)<<q;
   imgs[j]=q;back[q]=j;assignedNative|=jt;assignedImg|=qb;
   bool ok=extend(shPent+bool((natPent&jt)&&(shorts&qb)),left^jt,av^qb);
   if(ok)return true;
   imgs[j]=-1;back[q]=-1;assignedNative^=jt;assignedImg^=qb;
   if(hit)return false;
  }
  return false;
 }
};
int main(int argc,char** argv){ios::sync_with_stdio(false);
 W P;cin>>P;vector<W>N(30);for(W&x:N)cin>>x;int id,k;W s;
 while(cin>>id>>s>>k){vector<W>Z(k);for(W&z:Z)cin>>z;assert(is_sorted(Z.begin(),Z.end()));
 Solver so(N,P,Z,s);if(argc>1)so.cap=stoll(argv[1]); bool ok=so.dfs(0);
 cout<<id<<" "<<(ok?'S':so.hit?'O':'X')<<" "<<so.nodes;if(ok)for(int x:so.imgs)cout<<" "<<x;cout<<endl;}
}
