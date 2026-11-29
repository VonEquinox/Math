#include <bits/stdc++.h>
using namespace std;typedef unsigned long long U;const int W=32;struct B{U a[W]={};void set(int i){a[i/64]|=1ull<<(i%64);}void del(int i){a[i/64]&=~(1ull<<(i%64));}int first(int w=0)const{for(;w<W;w++)if(a[w])return w*64+__builtin_ctzll(a[w]);return -1;}int sz()const{int k=0;for(auto x:a)k+=__builtin_popcountll(x);return k;}};
B operator&(const B&x,const B&y){B z;for(int i=0;i<W;i++)z.a[i]=x.a[i]&y.a[i];return z;}
B G[2048];int mp[2048];vector<int>cur,best;long long nodes=0,cap;int target;
bool search(B av){if(++nodes>cap)return false;if(cur.size()>best.size())best=cur;if(best.size()>=target)return true;B l=av;int id[2048],cc[2048],k=0,co=0;
 while(l.first()>=0){co++;B h=l;int v,p=0;while((v=h.first(p))>=0){id[k]=v;cc[k++]=co;h.del(v);l.del(v);p=v/64;for(int j=p;j<W;j++)h.a[j]&=~G[v].a[j];}}
 for(int i=k-1;i>=0;i--){if(cur.size()+cc[i]<=best.size())break;int v=id[i];cur.push_back(v);if(search(av&G[v]))return true;cur.pop_back();av.del(v);if(nodes>cap)break;}return false;}
int main(int argc,char**argv){target=argc>1?atoi(argv[1]):12;cap=argc>2?atoll(argv[2]):100000;int n;cin>>n;assert(n<=2048);vector<B>A(n);vector<int>deg(n);
 for(int i=0;i<n;i++){int m;cin>>mp[i]>>m;while(m--){int j;cin>>j;A[i].set(j);A[j].set(i);}}
 vector<int>K(n);iota(K.begin(),K.end(),0);for(int i=0;i<n;i++)deg[i]=A[i].sz();sort(K.begin(),K.end(),[&](int a,int b){return deg[a]==deg[b]?a<b:deg[a]>deg[b];});B full;
 for(int i=0;i<n;i++){full.set(i);for(int j=0;j<n;j++)if(A[K[i]].a[K[j]/64]>>(K[j]%64)&1)G[i].set(j);}
 bool ok=search(full);cout<<(ok?"FOUND":nodes>cap?"OPEN":"EXACT")<<" "<<best.size()<<" "<<nodes;for(int v:best)cout<<" "<<mp[K[v]];cout<<endl;}
