// LNS witness finder only. Node caps and restricted neighbourhoods are never
// used as a lower bound. Every positive check is on 63 ORIGINAL incidence rows.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
struct C{U h;int id,cost;};vector<C>all;vector<int>cut;vector<U>A;using Arr=array<U,12>;const U FULL=(U(1)<<63)-1;vector<int>ans;long long nodes,NMAX;mt19937_64 R;U ls[3]={};int wgt(U m){return 10*pc(ls[0]&m)+2*pc(ls[1]&m)+pc(ls[2]&m);}
int dc(int id){if(id<0)return 0;return 60-wgt(A[id]);}U col(int id){if(id>=0)return A[id];return all[(-id)-1].h;}
bool rec(Arr a,int r,const vector<int>&dom,int used){
 if(!a[0])return true;if(!r||nodes++>NMAX||a[r])return false;
 U must=a[r-1],u=a[0];int rem=0,wt=0;for(int s=0;s<r;s++)rem+=pc(a[s]),wt+=wgt(a[s]);
 if(wt>60*r)return false;vector<int> cand;for(int j:dom){auto c=all[j];if((must&~c.h)||c.cost&&used||wgt(c.h&u)<wt-60*(r-1)||pc(c.h&u)<rem-32*(r-1))continue;cand.push_back(j);}if(cand.empty())return false;
 if(r==1){for(int j:cand)if(!(u&~all[j].h)){ans.push_back(all[j].id);return true;}return false;}
 // most restrictive row among nonzero demands; cannot miss any actual replacement if no cutoff.
 int ct[63]={};for(int j:cand)for(U x=all[j].h&u;x;x&=x-1)ct[__builtin_ctzll(x)]++;
 int i=-1;double best=-1;for(U x=u;x;x&=x-1){int v=__builtin_ctzll(x),d=0;while(d<r&&((a[d]>>v)&1))d++;if(!ct[v])return false;double sc=(d+.1)/(ct[v]+.1);if(sc>best){i=v;best=sc;}}
 U b=1ull<<i;vector<pair<double,int>> branch;for(int j:cand)if(all[j].h&b){double z=0;for(int k=0;k<r;k++)z+=(1+.25*k)*pc(all[j].h&a[k]);z+= double(R()%10000)/5000-0.1*all[j].cost;branch.emplace_back(-z,j);}sort(branch.begin(),branch.end());
 for(auto[p,j]:branch){auto c=all[j];Arr aa=a;for(int s=0;s<r;s++)aa[s]=(a[s]&~c.h)|a[s+1];if(rec(aa,r-1,cand,used||c.cost)){ans.push_back(c.id);return true;}if(nodes>NMAX)return false;}return false;
}
int main(int ac,char**av){if(ac<5)return 2;R.seed(ac>5?stoull(av[5]):912915);int it=atoi(av[3]);NMAX=stoull(av[4]);vector<int>vs;for(int s=1;s<128;s++)if(pc(s)<=3){ls[pc(s)-1]|=1ull<<vs.size();vs.push_back(s);}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U h=0;int e=(1<<i)|(1<<j);for(int k=0;k<63;k++)if(pc(vs[k]&e)==1)h|=1ull<<k;all.push_back({h,-1-(int)all.size(),0});}
 ifstream f(av[1],ios::binary);U u;while(f.read((char*)&u,8)){int id=A.size();A.push_back(u);int c=60-wgt(u);if(c==0||c==12||c==14||c==15||c==16)all.push_back({u,id,c});}
 vector<vector<int>>seeds;ifstream q(av[2]);string l;while(getline(q,l)){stringstream s(l);int g,o,e,v;s>>g>>o>>e;vector<int>a;for(int j=0;j<21;j++)if(e>>j&1)a.push_back(-1-j);while(s>>v)a.push_back(v);if(a.size()==25)seeds.push_back(a);}
 vector<int>dom(all.size());iota(dom.begin(),dom.end(),0);if(seeds.empty())return 2;long long total=0;vector<int>ix(25);iota(ix.begin(),ix.end(),0);
 for(int z=0;z<it;z++){const auto &s=seeds[R()%seeds.size()];int r=3+R()%6;shuffle(ix.begin(),ix.end(),R);array<int,63>cov{};vector<int>keep;int used=0;
  for(int j=r;j<25;j++){int id=s[ix[j]];keep.push_back(id);used|=dc(id)!=0;for(U x=col(id);x;x&=x-1)cov[__builtin_ctzll(x)]++;}
  Arr a{};bool far=0;for(int i=0;i<63;i++){int d=max(0,10-cov[i]);if(d>r){far=1;break;}for(int j=0;j<d;j++)a[j]|=1ull<<i;}if(far)continue;
  nodes=0;ans.clear();if(rec(a,r,dom,used)){keep.insert(keep.end(),ans.begin(),ans.end());while(keep.size()<25)keep.push_back(-1);assert(keep.size()==25);array<int,63>v{};for(int id:keep)for(U x=col(id);x;x&=x-1)v[__builtin_ctzll(x)]++;assert(*min_element(v.begin(),v.end())>=10);cout<<"WITNESS";for(int i:keep)cout<<' '<<i;cout<<"\nCOUNTS";for(int c:v)cout<<' '<<c;cout<<endl;return 0;}total+=nodes;if((z+1)%2000==0)cout<<"trials "<<z+1<<" nodes "<<total<<" seedcount "<<seeds.size()<<endl;}
 cout<<"NO PRIMAL WITNESS in "<<it<<" neighbourhoods; not an impossibility certificate. nodes "<<total<<endl;}
