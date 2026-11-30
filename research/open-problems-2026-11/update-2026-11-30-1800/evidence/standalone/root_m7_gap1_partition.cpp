#include<bits/stdc++.h>
using namespace std;using W=uint64_t;using N=uint32_t;
inline int pc(W x){return __builtin_popcountll(x);} inline int bit(W x){return __builtin_ctzll(x);}
struct Gro {N phys;W cand;};
struct Solver {
 const vector<N>& Z;
 int size, gap;
 const W F;
 vector<W> masks,omit;vector<int> contained[34][34];
 long long nodes=0,limit;bool cap=false;
 W answer[30]{},finishO=0;
 Solver(const vector<N>&z,const vector<int>&chart,long long lim):Z(z),size(chart.size()),gap(size-32),F((W(1)<<size)-1),limit(lim){
  assert(gap==0||gap==1);
  W R[11]{},q[2048]{};
  for(int h=0;h<size;h++)for(int k=0;k<11;k++)if(chart[h]>>k&1)R[k]|=W(1)<<h;
  map<W,W> A;
  for(int j=1;j<2048;j++){
   int b=bit(j);q[j]=q[j^(1<<b)]|R[b];
   if(pc(j)>5)continue;W z=F^q[j];
   if(pc(z)==4)A[z]|=gap?F^z:W(1)<<size;
   if(gap&&pc(z)==5)for(W t=z;t;t&=t-1){W b=t&-t;A[z^b]|=b;}
  }
  for(auto [a,o]:A){
   int k=masks.size();for(W t=a;t;t&=t-1)for(W u=a;u;u&=u-1)contained[bit(t)][bit(u)].push_back(k);
   masks.push_back(a);omit.push_back(o);
  }
 }
 bool dfs(N todo,W O,const vector<Gro>&part){
  if(++nodes>limit){cap=true;return false;}
  if(!todo){finishO=O;return true;}
  vector<int> best;
  int row=-1;
  // The partitions are exact by induction. At this level each possible next
  // vertex refines every old partition block into its present/absent subblocks.
  for(N t=todo;t;t&=t-1){
   int v=bit(t);
   W req=0,allow=0;
   array<pair<W,int>,4> needed{};
   int nk=0;
   for(Gro G:part){
    int k=pc(G.phys&Z[v]);
    if(!k)continue;
    allow|=G.cand;
    if(pc(G.cand)==k)req|=G.cand;
    else needed[nk++]={G.cand,k};
   }
   if(pc(allow)<4)return false;
   vector<int> a;
   auto test=[&](int k){
    if(!(O&omit[k]))return;
    W m=masks[k];
    if((m&allow)!=m||(m&req)!=req)return;
    for(int j=0;j<nk;j++)if(pc(m&needed[j].first)!=needed[j].second)return;
    a.push_back(k);
   };
   if(req){
    int b=bit(req), c=b;W z=req&(req-1);
    if(z)c=bit(z);
    if(z)for(W x=z&(z-1);x;x&=x-1)if(contained[b][bit(x)].size()<contained[b][c].size())c=bit(x);
    for(int k:contained[b][c])test(k);
   }else if(nk){
    int j=0;
    for(int s=1;s<nk;s++)if(pc(needed[s].first)<pc(needed[j].first))j=s;
    if(needed[j].second==1){
     for(W x=needed[j].first;x;x&=x-1)for(int k:contained[bit(x)][bit(x)])test(k);
    }else{
     // Every validated mask meets this group in exactly the prescribed size,
     // so use its smallest contained bit as a canonical de-duplication key.
     for(W x=needed[j].first;x;x&=x-1){int b=bit(x);
      for(int k:contained[b][b])if(bit(masks[k]&needed[j].first)==b)test(k);}
    }
   }else for(int k=0;k<(int)masks.size();k++)test(k);
   if(a.empty())return false;
   if(row<0||a.size()<best.size()){best=move(a);row=v;if(best.size()==1)break;}
  }
  N left=todo^(N(1)<<row);
  for(int k:best){
   vector<Gro> next;next.reserve(part.size()+4);W m=masks[k];
   for(Gro G:part){
    W C=G.cand&m,D=G.cand^C;N P=G.phys&Z[row],Q=G.phys^P;
    if(C)next.push_back({P,C});
    if(D)next.push_back({Q,D});
   }
   answer[row]=m;
   if(dfs(left,O&omit[k],next))return true;
   if(cap)return false;
  }
  return false;
 }
 bool run(){
  if(masks.size()<30)return false;
  return dfs((N(1)<<30)-1,gap?F:W(1)<<size,{{~N(0),F}});
 }
};
int main(int argc,char**argv){
 ios::sync_with_stdio(false); int size=argc>2?stoi(argv[2]):33;
 vector<N>Z(30);for(N&x:Z)cin>>x;int k;
 while(cin>>k){
  vector<int>C(size);for(int&x:C)cin>>x;bool ok;
  Solver q(Z,C,argc>1?stoll(argv[1]):200000);
  ok=q.run();
  cout<<k<<" "<<(ok?'S':q.cap?'O':'X')<<" "<<q.nodes<<" "<<q.masks.size();
  if(ok){cout<<" "<<q.finishO;for(auto a:q.answer)cout<<" "<<a;}
  cout<<endl;
 }
}
