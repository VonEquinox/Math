// Exact check for rank-seven signed cases. Each input line is Q decimal
// column masks, a colon, and the decimal positive-cell mask.
// Usage: ./explicit7 P Q < signed-cases.txt.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using U=uint64_t;using L=uint64_t;
inline int pop(U x){return __builtin_popcountll(x);}
inline int bit(U x){return __builtin_ctzll(x);}
struct UF{
 int par[128],v[128]={};
 UF(){for(int i=0;i<128;i++)par[i]=i;}
 pair<int,int> get(int i){int t=0;while(par[i]!=i){t^=v[i];i=par[i];}return {i,t};}
 bool neq(int i,int j){auto [x,a]=get(i);auto [y,b]=get(j);if(x==y)return (a^b)==1;par[x]=y;v[x]=1^a^b;return true;}
};
int main(int argc,char**argv){
 int P=atoi(argv[1]),Q=atoi(argv[2]),nsh=0;L num=0,mrg=0,el=0,fc=0,fail=0;string line;
 while(getline(cin,line)){
  if(line.empty())continue; nsh++;istringstream ss(line);int n=0;
  vector<int>C(Q),R(P),sr,sc,idx(P*Q,-1);vector<U> colcells(Q),rowcells(P);
  for(int j=0;j<Q;j++){ss>>C[j];for(int i=0;i<P;i++)if(C[j]>>i&1){R[i]|=1<<j;idx[i*Q+j]=n;rowcells[i]|=1ULL<<n;colcells[j]|=1ULL<<n;sr.push_back(i);sc.push_back(j);n++;}}
  assert(n<=35);
  UF uf;bool ok=true;
  for(int i=0;i<P;i++)for(int l=0;l<i;l++){int both=R[i]&R[l];if(pop(both)==1){int j=bit(both);ok&=uf.neq(idx[i*Q+j],idx[l*Q+j]);}}
  for(int j=0;j<Q;j++)for(int k=0;k<j;k++){int both=C[j]&C[k];if(pop(both)==1){int i=bit(both);ok&=uf.neq(idx[i*Q+j],idx[i*Q+k]);}}if(!ok)continue;
  U base=0;unordered_map<int,U> G;for(int i=0;i<n;i++){auto [t,c]=uf.get(i);if(c)base|=1ULL<<i;G[t]|=1ULL<<i;}
  vector<U> comp;for(auto e:G)comp.push_back(e.second);
  vector<U> rAll(1<<P),cAll(1<<Q);for(int x=1;x<(1<<P);x++)rAll[x]=rAll[x&(x-1)]|rowcells[bit(x)];for(int y=1;y<(1<<Q);y++)cAll[y]=cAll[y&(y-1)]|colcells[bit(y)];
  vector<pair<int,int>> rp,cp;for(int i=0;i<P;i++)for(int k=0;k<i;k++)if(pop(R[i]&R[k])>=2)rp.push_back({i,k});
  for(int j=0;j<Q;j++)for(int l=0;l<j;l++)if(pop(C[j]&C[l])>=2)cp.push_back({j,l});
  vector<pair<int,int>> piv;for(int i=0;i<P;i++)for(int j=0;j<Q;j++)if(!(R[i]>>j&1)&& n-pop(R[i])-pop(C[j])<=27)piv.push_back({i,j});
  U explicitPos=0;char colon=' ';ss>>colon>>explicitPos;assert(colon==':');
  U pos=explicitPos;assert(comp.size()<63);U count=1;
  for(U k=0;k<count;k++){
   if(k)pos^=comp[bit((U)k)];++num;
   // Use small arrays for known zero/positive in each row and column.
   int rpnt[16]={},cpnt[16]={};U y=pos;while(y){int a=bit(y);y&=y-1;rpnt[sr[a]]|=1<<sc[a];cpnt[sc[a]]|=1<<sr[a];}
   bool cut=false;
   for(auto [i,j]:rp){int s=R[i]&R[j];if(!((rpnt[i]^rpnt[j])&s)&&pop(rpnt[i]&s)<=1){cut=true;break;}}
   if(!cut)for(auto [i,j]:cp){int s=C[i]&C[j];if(!((cpnt[i]^cpnt[j])&s)&&pop(cpnt[i]&s)<=1){cut=true;break;}}
   if(cut){++mrg;continue;}
   // For exactly eight rows, keep the other seven as standard row-basis tags.
   // All eligible source rows may have a common tiny coefficient. The missing
   // source positions are filled one target column at a time after that choice.
   if(P==8)for(int i=0;i<P&&!cut;i++){
       int sources=((1<<P)-1)^(1<<i),zeros=R[i]^rpnt[i];
       for(int v=zeros;v;v&=v-1)sources&=~cpnt[bit(v)];
       bool ok0=true;for(int v=rpnt[i];v;v&=v-1)if(!(sources&~C[bit(v)])){ok0=false;break;}
       if(ok0)cut=true;}
   if(Q==8)for(int j=0;j<Q&&!cut;j++){
       int sources=((1<<Q)-1)^(1<<j),zeros=C[j]^cpnt[j];
       for(int v=zeros;v;v&=v-1)sources&=~rpnt[bit(v)];
       bool ok0=true;for(int v=cpnt[j];v;v&=v-1)if(!(sources&~R[bit(v)])){ok0=false;break;}
       if(ok0)cut=true;}
   if(cut){++mrg;continue;}
   for(auto [i,j]:piv){int cand=cpnt[j];bool conflict=false;while(cand){int h=bit(cand);cand&=cand-1;if((R[h]^rpnt[h])&rpnt[i]){conflict=true;break;}}if(!conflict){cut=true;break;}}
   if(cut){++el;continue;}
   unordered_map<U,pair<int,int>> opts;
   for(int x=1;x<(1<<P);x++){
    int zcols=0;int b=x;while(b){int i=bit(b);b&=b-1;zcols|=R[i]^rpnt[i];}
    int allowed=((1<<Q)-1)^zcols;
    for(int cs=allowed;cs;cs=(cs-1)&allowed){
     U ec=rAll[x]&cAll[cs];if(!ec||opts.count(ec))continue;
     UF f;bool forest=true;U m=ec;
     while(m){int a=bit(m);m&=m-1;int i=f.get(sr[a]).first,j=f.get(P+sc[a]).first;if(i==j){forest=false;break;}f.par[i]=j;}
     if(forest)opts.emplace(ec,make_pair(x,cs));
    }
   }
   vector<vector<U>> db(n);for(auto&o:opts){U m=o.first;while(m){db[bit(m)].push_back(o.first);m&=m-1;}}
   for(auto&o:db)sort(o.begin(),o.end(),[](U a,U b){return pop(a)>pop(b);});
   vector<U> cert;
   auto go=[&](auto&&g,U left,int remain)->bool{
    if(!left)return true;if(!remain)return false;
    int i=bit(left);
    for(U z:db[i])if((z&left)==z){cert.push_back(z);if(g(g,left^z,remain-1))return true;cert.pop_back();}
    return false;
   };
   if(!go(go,pos,7)){fail++;cout<<"FAIL shape "<<line<<" positive "<<pos<<"\n";continue;}
   // Recheck coverage, consistency and private forest from the selected row/column masks.
   U cur=0;for(U z:cert){auto [x,cs]=opts.at(z);assert((rAll[x]&cAll[cs])==z&& z&&(z&pos)==z&&!(cur&z));cur|=z;UF vf;U tmp=z;
     while(tmp){int e=bit(tmp);tmp&=tmp-1;int i=vf.get(sr[e]).first,j=vf.get(P+sc[e]).first;assert(i!=j);vf.par[i]=j;}}
   assert(cur==pos&&cert.size()<=7);fc++;
  }
 }
 cerr<<"shapes "<<nsh<<" parity "<<num<<" merge "<<mrg<<" elbow "<<el<<" forest "<<fc<<" failed "<<fail<<"\n";return fail?1:0;
}
