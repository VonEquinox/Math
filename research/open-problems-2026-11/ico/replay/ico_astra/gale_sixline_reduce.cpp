/* Canonical ordinary rank matroid + actual positive circuits, with colours the true ray multiplicities. This reduction never infers projective dependence from allowed-only support. */
#include <bits/stdc++.h>
using namespace std;struct Ty{vector<int>C;array<int,64>r;};int main(int argc,char**argv){
 ifstream T("/tmp/ico_sixline_table.dat");int N;T>>N;vector<Ty>A(N);for(int nn=0;nn<N;nn++){int ci,k,g;T>>ci>>k>>g;auto&t=A[ci];t.C.resize(k);for(int &x:t.C)T>>x;for(int &x:t.r)T>>x;int v;for(int i=0;i<12*g;i++)T>>v;}
 vector<array<int,3>>tri;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)tri.push_back({i,j,k});
 ifstream f(argv[1]);ofstream out(argv[2]),prov(argv[3]);map<vector<int>,int>keys;map<int,int>byN;int ci,z,n,Nmax=0;string m;int in=0;while(f>>ci>>z>>m>>n){
  vector<int>oldcodes(n);for(int &x:oldcodes)f>>x;in++;array<pair<int,int>,6>col;for(int i=0;i<6;i++)col[i]=minmax(int(m[2*i]-'a'),int(m[2*i+1]-'a'));auto sorted=col;sort(sorted.begin(),sorted.end());
  vector<int>best;vector<int>dir(12);int live=0;for(int i=0;i<12;i++)if(m[i]!='a')live|=1<<i;vector<int>ac;for(int c:A[ci].C)if(!(c&~live))ac.push_back(c);
  array<int,6>p={0,1,2,3,4,5};do{bool ok=true;for(int i=0;i<6;i++)ok&=sorted[i]==col[p[i]];if(!ok)continue;
   int bad=0;for(int i=0;i<20;i++){auto t=tri[i];if(A[ci].r[(1<<p[t[0]])|(1<<p[t[1]])|(1<<p[t[2]])]<3)bad|=1<<i;}
   vector<int>key={z};for(auto [l,h]:sorted)key.push_back(l*12+h);key.push_back(bad);if(!best.empty()&&bad>best[7])continue;
   auto ff=[&](auto&&self,int t)->void{
    if(t<6){int j=p[t];for(int u=0;u<2;u++)if(m[2*j+u]-'a'==sorted[t].first){dir[2*j+u]=2*t;dir[2*j+(1-u)]=2*t+1;self(self,t+1);}return;}
    int ih=key.size();for(int v:ac){int s=0;for(int b=v;b;b&=b-1)s|=1<<dir[__builtin_ctz(b)];key.push_back(s);}sort(key.begin()+ih,key.end());if(best.empty()||key<best)best=key;key.resize(ih);
   };ff(ff,0);
  }while(next_permutation(p.begin(),p.end()));
  assert(!best.empty());auto [it,fresh]=keys.emplace(best,keys.size());int i=it->second;prov<<ci<<" "<<z<<" "<<m<<" "<<n<<" "<<i<<"\n";if(fresh){out<<i<<" "<<n<<" ";for(int a:best)out<<a<<" ";out<<"\n";byN[n]++;Nmax=max(Nmax,n);}
 }
 cout<<"raw "<<in<<", rank-plus-true-ray-plus-positive-circuit structures "<<keys.size()<<", maxN "<<Nmax<<", count by N ";for(auto [n,k]:byN)cout<<n<<":"<<k<<",";cout<<endl;}
