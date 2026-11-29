#include <bits/stdc++.h>
using namespace std;using P=array<int,7>;using u64=uint64_t;
struct Gp{int id,n;vector<P> gen;vector<int> row;ofstream out;set<vector<int>> exists;Gp(Gp&&)=default;Gp()=default;};
u64 key(const P&a){u64 x=0;for(int c:a)x=(x<<7)+c+64;return x;}
int main(int ac,char**av){
 string path=ac>1?av[1]:".";vector<int> st;for(int i=1;i<128;i++)if(__builtin_popcount(i)<=3)st.push_back(i);
 vector<Gp> v;ifstream gs(path+"/groups.txt");int id,n,ng;
 while(gs>>id>>n>>ng){Gp q;q.id=id;q.n=n;string w;for(int j=0;j<ng;j++){gs>>w;P a;for(int i=0;i<7;i++)a[i]=w[i]-'0';q.gen.push_back(a);}set<int> se;
 for(int s:st){if(se.count(s))continue;q.row.push_back(s);vector<int>o={s};se.insert(s);for(int i=0;i<(int)o.size();i++)for(auto g:q.gen){int t=0;for(int a=0;a<7;a++)if(o[i]>>a&1)t|=1<<g[a];if(se.insert(t).second)o.push_back(t);}}
 q.out.open(path+"/g"+to_string(id)+".txt");q.out<<q.row.size();for(int s:q.row)q.out<<" "<<s;q.out<<endl;v.push_back(move(q));}
 ifstream fs(path+"/classes.txt");int d,wt;while(fs>>d>>wt){
  P a;for(int&x:a)fs>>x;vector<P> normals;unordered_map<u64,int> idx;vector<u64> dirs; 
  do{idx[key(a)]=normals.size();normals.push_back(a);}while(next_permutation(a.begin(),a.end()));
  for(auto &g:v){
    vector<char> was(normals.size(),0);vector<int> o;
    for(int ci=0;ci<(int)normals.size();ci++){
     if(was[ci])continue;o.clear();o.push_back(ci);was[ci]=1;
     for(int k=0;k<(int)o.size();k++)for(auto& perm:g.gen){P pp;for(int i=0;i<7;i++)pp[i]=normals[o[k]][perm[i]];int j=idx.at(key(pp));if(!was[j]){was[j]=1;o.push_back(j);}}
     int sz=o.size();if(sz>40||sz*(60-wt)>72)continue;
     vector<int> ve;ve.push_back(sz);for(int r:g.row){int nr=0;for(int j:o){int sum=0;for(int h=0;h<7;h++)if(r>>h&1)sum+=normals[j][h];if(sum==d)nr++;}ve.push_back(nr);}
     if(!g.exists.insert(ve).second)continue;
     g.out<<wt<<" "<<d;for(int h:normals[ci])g.out<<" "<<h;for(int u:ve)g.out<<" "<<u;g.out<<"\n";
    }
  }
 }
 for(auto&g:v){cout<<g.id<<" order "<<g.n<<" rows "<<g.row.size()<<" cols "<<g.exists.size()<<endl;}
}
