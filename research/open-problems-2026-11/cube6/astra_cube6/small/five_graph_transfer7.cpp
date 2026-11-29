// Exact monotone closure of all possible five-dimensional cut multigraphs.
// No exclusions beyond exhaustive necessary graph filters and the proved E>=9
// lower bound enter this file. Lower/upper cut count on marked edge subfamilies.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U s){return __builtin_popcountll(s);}int pw[16];
struct S6{array<int,6>p;array<int,15>tr;};
int main(int ac,char**av){
 string in=av[1],out=av[2];vector<int>E5,E6;map<int,int>idx5;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)idx5[1<<i|1<<j]=E5.size(),E5.push_back(1<<i|1<<j);
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)E6.push_back(1<<i|1<<j);
 array<int,6>prm={0,1,2,3,4,5};vector<S6>ps;do{S6 z;z.p=prm;for(int j=0;j<15;j++){int a=0;for(int q=0;q<6;q++)if(E5[j]>>q&1)a|=1<<prm[q];z.tr[j]=idx5.at(a);}ps.push_back(z);}while(next_permutation(prm.begin(),prm.end()));
 pw[0]=1;for(int i=0;i<15;i++)pw[i+1]=pw[i]*3;vector<int>codes;{
 ifstream f("mg-7-17.txt");set<int>bad;{ifstream bf("five7-negative-graphids.txt");int z;while(bf>>z)bad.insert(z);};int id,E;while(f>>id>>E){array<int,15>m;for(int&x:m)f>>x;if(E<6||bad.count(id))continue;for(auto&s:ps){int v=0;for(int j=0;j<15;j++)v+=m[j]*pw[s.tr[j]];codes.push_back(v);}}}
 sort(codes.begin(),codes.end());codes.erase(unique(codes.begin(),codes.end()),codes.end());cerr<<"potential labeled five-graphs "<<codes.size()<<endl;
 vector<int>gs;vector<array<vector<int>,21>>J;{ifstream f(in);int id,g,e,o,n;while(f>>id>>g>>e>>o>>n){for(int i=0;i<63;i++){int d;f>>d;}gs.push_back(g);array<vector<int>,21>jj;
  for(int i=0;i<21;i++)if(g>>i&1){int pair=E6[i],u=__builtin_ctz(pair),v=__builtin_ctz(pair&(pair-1)),jmap[7];for(int a=0;a<7;a++)jmap[a]=a==v?u:a>v?a-1:a;
   jj[i].assign(15,0);for(int a=0;a<21;a++)if(i!=a&&(g>>a&1)){int z=0;for(int b=0;b<7;b++)if(E6[a]>>b&1)z|=1<<jmap[b];int idx=idx5.at(z);jj[i][idx]++;assert(jj[i][idx]<=2);}}
 J.push_back(move(jj));}}
 // S representative families: plain all-edges; single star; internal/boundary
 // of a two- or three-label set; complement star; disjoint matching; paths.
 set<int> ss;auto em=[&](auto pred){int q=0;for(int i=0;i<15;i++)if(pred(E5[i]))q|=1<<i;return q;};
 ss.insert((1<<15)-1);for(int v:{1,3,7,15,31}){ss.insert(em([&](int e){return (e&v)==e;}));ss.insert(em([&](int e){return pc(e&v)==1;}));ss.insert(em([&](int e){return (e&v)!=0;}));}
 ss.insert((1<<idx5[3])|(1<<idx5[12])|(1<<idx5[48]));ss.erase(0);set<int>seen;vector<vector<array<int,4>>>rows(gs.size());
 for(int S:ss){if(seen.count(S))continue;map<int,array<int,15>> mapS;for(auto&qq:ps){int z=0;for(int i=0;i<15;i++)if(S>>qq.tr[i]&1)z|=1<<i;mapS.emplace(z,qq.tr);seen.insert(z);}
  vector<unsigned char>lo(pw[15],100),hi(pw[15],0);
  for(int z:codes){int r=z,v=0;for(int j=0;j<15;j++){if(S>>j&1)v+=r%3;r/=3;}lo[z]=v;hi[z]=v;}
  for(int j=0;j<15;j++){int stride=pw[j];for(int st=0;st<pw[15];st+=3*stride)for(int a=st;a<st+stride;a++){int b=a+stride,c=b+stride;
     lo[b]=min(lo[b],lo[c]);lo[a]=min(lo[a],lo[b]);hi[b]=max(hi[b],hi[c]);hi[a]=max(hi[a],hi[b]);}}
  for(int g=0;g<(int)gs.size();g++)for(int e=0;e<21;e++)if(gs[g]>>e&1)for(auto&[s,tr]:mapS){auto&j=J[g][e];int z=0,base=0;for(int h=0;h<15;h++){z+=j[h]*pw[tr[h]];if(s>>h&1)base+=j[h];}int l=lo[z]-base,u=hi[z]-base;
   if(l>0||u<18-pc(gs[g]))rows[g].push_back({e,s,l,u});}
 }
 ofstream fo(out);for(int i=0;i<(int)gs.size();i++){fo<<i<<" "<<rows[i].size()<<"\n";for(auto r:rows[i])fo<<r[0]<<" "<<r[1]<<" "<<r[2]<<" "<<r[3]<<"\n";}
 cout<<"graphs "<<gs.size()<<" labelled edge classes "<<seen.size()<<endl;
}
