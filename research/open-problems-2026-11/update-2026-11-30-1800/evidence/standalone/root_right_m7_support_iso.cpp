#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
U mix(U a){a^=a>>33;a*=0xff51afd7ed558ccdULL;a^=a>>33;a*=0xc4ceb9fe1a85ec53ULL;a^=a>>33;return a;}
U add(U a,U b){return mix(a^mix(b+0x9e3779b97f4a7c15ULL));}
int pc(int a){return __builtin_popcount(a);}int bit(int a){return __builtin_ctz(a);}
struct Chart{
 vector<int>C;
 array<U,11> color{};
 int pairc[11][11]{};
 U key=0;
 int id,gap;
 Chart(vector<int> c,int i,int g):C(move(c)),id(i),gap(g){
  sort(C.begin(),C.end());assert(C.size()==32);
  int d[11]{};
  for(int h:C){
   const int k=1<<(6*(pc(h)-2));
   for(int z=h;z;z&=z-1){int a=bit(z);d[a]+=k;for(int q=z&(z-1);q;q&=q-1){int b=bit(q);pairc[a][b]+=k;pairc[b][a]+=k;}}
  }
  for(int j=0;j<11;j++){
   array<U,11>R;
   for(int k=0;k<11;k++)R[k]=(U(pairc[j][k])<<18)|U(d[k]);
   sort(R.begin(),R.end());U a=mix(d[j]);
   for(U k:R)a=add(a,k);
   color[j]=a;
  }
  array<U,32>H;
  for(int j=0;j<32;j++){
   array<U,4>q{};int n=0;
   for(int s=C[j];s;s&=s-1)q[n++]=color[bit(s)];
   sort(q.begin(),q.begin()+n);U a=mix(n);
   for(int i=0;i<n;i++)a=add(a,q[i]);
   H[j]=a;
  }
  sort(H.begin(),H.end());for(U x:H)key=add(key,x);
 }
};
struct Iso{
 const Chart&a;const Chart&b;
 array<int,11> opt{};
 array<int,11> mapping{};
 array<bool,2048> B{};
 Iso(const Chart&x,const Chart&y):a(x),b(y){
  for(int j=0;j<11;j++)for(int k=0;k<11;k++)if(a.color[j]==b.color[k])opt[j]|=1<<k;
  for(int c:b.C)B[c]=true;
 }
 bool go(int done,int used){
  if(done==2047)return true;
  int left=done^2047, free=used^2047;
  int pos=-1,w=0,best=99;
  for(int z=left;z;z&=z-1){
   int j=bit(z),a0=opt[j]&free;
   for(int q=a0;q;q&=q-1){
    int k=bit(q);
    for(int d=done;d;d&=d-1){int h=bit(d);if(a.pairc[j][h]!=b.pairc[k][mapping[h]]){a0^=1<<k;break;}}
   }
   int n=pc(a0);if(n<best){pos=j;w=a0;best=n;if(!best)return false;}
  }
  int D=done|(1<<pos);
  for(int z=w;z;z&=z-1){int k=bit(z);mapping[pos]=k;bool ok=true;
   for(int c:a.C)if((c&D)==c&&(c>>pos&1)){int t=0;
    for(int v=c;v;v&=v-1)t|=1<<mapping[bit(v)];
    if(!B[t]){ok=false;break;}
   }
   if(ok&&go(D,used|(1<<k)))return true;
  }
  return false;
 }
};
int main(){
 ios::sync_with_stdio(false);
 vector<Chart> dictionary;
 unordered_map<U,vector<int>> bins;
 int i,n;long long equalOld=0,equalNew=0,uniqueNew=0;map<int,int> ID;
 bool anchored=false;
 while(cin>>i>>n){
  vector<int>C(n);for(int&x:C)cin>>x;
  if(n==33&&!anchored){anchored=true;cerr<<"cold reference profiles "<<dictionary.size()<<endl;}
  for(int d=(n==32?-1:0);d<n-32+32;d++){
   vector<int>v=C;if(d>=0)v.erase(v.begin()+d);
   Chart ch(v,i,d);
   auto& pool=bins[ch.key];
   bool present=false;
   for(int j:pool){
    const Chart&o=dictionary[j];Iso p(ch,o);
    if(p.go(0,0)){
     present=true;
     if(n==33){
      if(o.gap<0)equalOld++;
      else equalNew++;
      cout<<i<<" "<<d<<" "<<o.id<<" "<<o.gap;
      for(int a:p.mapping)cout<<" "<<a;
      cout<<'\n';
     }
     break;
    }
   }
   if(!present){
    if(n==33){uniqueNew++;cout<<i<<" "<<d<<" "<<i<<" "<<d<<'\n';}
    pool.push_back(dictionary.size());dictionary.push_back(move(ch));
   }
   if(n==32)break;
  }
 }
 cerr<<"new modes match N32 reference "<<equalOld<<", modes match earlier N33 "<<equalNew<<", new distinct representative modes "<<uniqueNew<<endl;
}
