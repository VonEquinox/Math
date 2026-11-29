#include <bits/stdc++.h>
using namespace std;using P=array<int,7>;using U=uint64_t;
vector<P> part;vector<int> bl, lm,smallm;
void pgen(P &p,int i,int max0){if(i==7){if(max0>=2&&max0<=5){part.push_back(p);bl.push_back(max0+1);}return;}for(int r=0;r<=max0+1;r++){p[i]=r;pgen(p,i+1,max(r,max0));}}
U normal(const P&v,int d){U x=0;for(int i=0;i<63;i++){int a=0,s=smallm[i];for(int j=0;j<7;j++)if(s>>j&1)a+=v[j];if(a==d)x|=1ull<<i;}return x;}
int main(int argc,char**argv){
 for(int i=1;i<128;i++)if(__builtin_popcount(i)<=3)smallm.push_back(i);
 P r{};pgen(r,1,0);vector<U>reach;for(auto &p:part){U mask=0;for(int i=0;i<(int)smallm.size();i++){int s=smallm[i];bool ok=true;for(int j=0;j<7;j++)for(int k=0;k<j;k++)if(p[j]==p[k]&&((s>>j^s>>k)&1))ok=false;if(ok)mask|=1ull<<i;}reach.push_back(mask);}
 string dir=argc>1?argv[1]:".";ifstream gf(dir+"/groups.txt");int id,n,ng;
 while(gf>>id>>n>>ng){vector<P>gen;for(int i=0;i<ng;i++){P a;string st;gf>>st;for(int j=0;j<7;j++)a[j]=st[j]-'0';gen.push_back(a);}map<U,int> mp;for(int i=0;i<(int)reach.size();i++)mp[reach[i]]=i;
 vector<int> rep;vector<char>seen(part.size());for(int j=0;j<(int)part.size();j++)if(!seen[j]){
   vector<int>o={j};seen[j]=1;rep.push_back(j);for(int h=0;h<(int)o.size();h++)for(auto&g:gen){
     U trans=0,x=reach[o[h]];while(x){int i=__builtin_ctzll(x);x&=x-1;int m=0;for(int j=0;j<7;j++)if(smallm[i]>>j&1)m|=1<<g[j];trans|=1ull<<(lower_bound(smallm.begin(),smallm.end(),m)-smallm.begin());}
     int k=mp.at(trans);if(!seen[k]){seen[k]=1;o.push_back(k);}
   }
 }
 ifstream f(dir+"/g"+to_string(id)+".txt");if(!f)continue;ofstream out(dir+"/pc"+to_string(id)+".txt");string l;getline(f,l);int nr;istringstream is(l);is>>nr;
 for(int i:rep){int b=bl[i];out<<(b==6?1:b==5?2:b==4?3:5)<<' ';}out<<"\n";
 while(getline(f,l)){istringstream t(l);int w,d,sz;P a;t>>w>>d;for(int &x:a)t>>x;t>>sz;if(sz>11||sz*(60-w)>72){out<<'-'<<'\n';continue;}
  set<P>s={a};vector<P>o={a};for(int h=0;h<(int)o.size();h++)for(auto&g:gen){P b;for(int j=0;j<7;j++)b[j]=o[h][g[j]];if(s.insert(b).second)o.push_back(b);}
  vector<U> planes;for(auto &b:o)planes.push_back(normal(b,d));assert(planes.size()==(unsigned)sz);
  for(int j:rep){int z=0;for(auto &q:planes)z+=!(q&reach[j]);out<<z<<' ';}out<<"\n";
 }cout<<id<<" orbits-of-projection-restrictions "<<rep.size()<<endl;
 }
}
