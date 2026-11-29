#include <bits/stdc++.h>
using namespace std; using M=uint64_t; M bit(int i){return 1ull<<i;}int sz(M m){return __builtin_popcountll(m);}int n,nf;vector<M> tar(98);int C[36],s2t[36],t2s[36];vector<int>inc[36];M plane[36][36][36];unordered_map<M,vector<M>>pool[6];vector<array<int,3>>qu[36];uint64_t nodes=0,lim=500000000;bool timeout0=false;
M domain(int t,M used){
 M av=(bit(n)-1)^used;
 for(int f:inc[t]){
  M p=0;for(M z=tar[f];z;z&=z-1){int x=__builtin_ctzll(z);if(t2s[x]>=0)p|=bit(t2s[x]);}
  if(!p)continue;
  M out=0;auto it=pool[sz(tar[f])].find(p);if(it==pool[sz(tar[f])].end())return 0;
  for(M y:it->second)if(!(y&(used^p)))out|=y;
  av&=out;if(!av)return 0;
 }
 #ifndef NO_QUAD
 for(M z=av;z;z&=z-1){int s=__builtin_ctzll(z);for(auto a:qu[s]){
  int i=s2t[a[0]],j=s2t[a[1]],k=s2t[a[2]];if(i>=0&&j>=0&&k>=0&&!(plane[i][j][k]&bit(t))){av^=bit(s);break;}}}
#endif
 return av;
}
bool search(M u,int depth){if(++nodes>=lim){timeout0=true;return false;}if(depth==n)return true;int best=-1,zbest=10000;M d=0,uni=0;
 for(int t=0;t<n;t++)if(t2s[t]<0){M y=domain(t,u);if(!y)return false;uni|=y;int k=sz(y);if(k<zbest){zbest=k;d=y;best=t;}}
 if(sz(uni)<n-depth)return false;
 for(;d;d&=d-1){int s=__builtin_ctzll(d);s2t[s]=best;t2s[best]=s;if(search(u|bit(s),depth+1))return true;s2t[s]=t2s[best]=-1;if(timeout0)return false;}return false;
}
int main(int argc,char**argv){if(argc>1)lim=stoull(argv[1]);cin>>n>>nf;tar.resize(nf);for(M&f:tar)cin>>f;int num=0;cin>>num;while(num--){int v[4];for(int &i:v)cin>>i;sort(v,v+4);do{plane[v[0]][v[1]][v[2]]|=bit(v[3]);}while(next_permutation(v,v+4));}
 for(int i=0;i<n;i++)for(int f=0;f<nf;f++)if(tar[f]&bit(i))inc[i].push_back(f);
 int modes;cin>>modes;for(int test=0;test<modes;test++){string id;cin>>id;for(int i=0;i<n;i++)cin>>C[i];for(int h=0;h<6;h++)pool[h].clear();for(int i=0;i<n;i++)qu[i].clear();set<M>fc;
 for(int a=0;a<2048;a++){M v=0;for(int i=0;i<n;i++)if((C[i]&a)==C[i])v|=bit(i);if(sz(v)>=2&&sz(v)<=5)fc.insert(v);}
 for(M a:fc){int k=sz(a);for(M q=a;q;q=(q-1)&a)pool[k][q].push_back(a);}
 int nqu=0;for(int a=0;a<n;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++)for(int d=0;d<c;d++)if(sz(C[a]|C[b]|C[c]|C[d])<=5 && (sz(C[a])==3||sz(C[b])==3||sz(C[c])==3||sz(C[d])==3)){nqu++;qu[a].push_back({b,c,d});qu[b].push_back({a,c,d});qu[c].push_back({a,b,d});qu[d].push_back({a,b,c});}
 memset(s2t,-1,sizeof s2t);memset(t2s,-1,sizeof t2s);nodes=0;timeout0=false;bool yes=false;
 for(int t=0;t<(n==32?2:1);t++){s2t[0]=t;t2s[t]=0;yes=search(1,1);s2t[0]=t2s[t]=-1;if(yes||timeout0)break;}
 cout<<id<<" n "<<n<<" necessary-quads "<<nqu<<" branches "<<nodes<<" "<<(timeout0?"OPEN":yes?"FOUND":"NONE")<<endl;}}
