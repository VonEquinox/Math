// Conditional on a full optimal 4D template obtained by folding a CUT TRIANGLE,
// the complementary 48 vertices form three 16-point sheets. Within a template
// plane's marked fibre, the trace on a sheet must be ONE entire level set of
// the same fixed affine linear form. All level sets are pairwise disjoint.
// The integer 16-point feasibility checks below are strictly necessary;
// timeouts always retain the domain, never reject it.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U s){return __builtin_popcountll(s);}int bit(int j){return 1<<j;}struct C{int g,o;vector<int>t,q;vector<vector<int>>js;};vector<U>A;vector<int>E,e7,V;array<int,128>id;array<array<array<int,16>,3>,35>sheet;vector<array<int,63>>D;using CV=array<unsigned char,16>;struct Option{CV marks{};};struct Group{int q;vector<int>m;vector<CV>op;};struct S{
 vector<Group>G;vector<array<int,16>>mx;vector<int>Y;vector<vector<short>>cap;int nodes=0,lim;vector<unordered_set<U>>no;bool open=false;
 S(C&c,int pi,int sh,int limit,int forcedT=-1,int forcedMask=0):lim(limit){auto ai=sheet[pi][sh];CV target{};int active=0;for(int i=0;i<16;i++){target[i]=D[c.g][ai[i]];if(target[i])active|=1<<i;}
  if(forcedT>=0){for(int i=0;i<16;i++)if(target[i]&&(forcedMask>>i&1))target[i]--;}
  for(int t=0;t<c.q.size();t++){int q=c.q[t]-(t==forcedT);if(!q)continue;vector<int>sz;for(int j:c.js[t]){int a=0;for(int i=0;i<16;i++)if(A[j]>>ai[i]&1)a|=1<<i;sz.push_back(a&active);}sort(sz.begin(),sz.end());sz.erase(unique(sz.begin(),sz.end()),sz.end());for(int ii=0;ii<sz.size();ii++)for(int jj=0;jj<ii;jj++)assert(!(sz[ii]&sz[jj]));if(sz.size()>1&&sz[0]==0)sz.erase(sz.begin());if(sz.size()==1){int a=sz[0];for(int i=0;i<16;i++)if(a>>i&1)target[i]=max(0,int(target[i])-q);continue;}
   Group a;a.q=q;a.m=sz;CV z{};auto fill=[&](auto&&f,int start,int r)->void{if(!r){a.op.push_back(z);return;}for(int k=start;k<sz.size();k++){for(int i=0;i<16;i++)z[i]+=(sz[k]>>i)&1;f(f,k,r-1);for(int i=0;i<16;i++)z[i]-=(sz[k]>>i)&1;}};fill(fill,0,q);G.push_back(move(a));}
  sort(G.begin(),G.end(),[](auto&a,auto&b){return a.op.size()<b.op.size();});int g=G.size();mx.resize(g+1);mx[g].fill(0);for(int j=g-1;j>=0;j--){mx[j]=mx[j+1];for(int i=0;i<16;i++)for(int a:G[j].m)if(a>>i&1){mx[j][i]+=G[j].q;break;}}
  Y.push_back(active);for(int lev=1;lev<8;lev++){int m=0;for(int i=0;i<16;i++)if(target[i]>=lev)m|=bit(i);if(m)Y.push_back(m);}
  // Per-level complement v. parallel bins and pairs of the tightest deficits.
  for(auto &q:G)for(int m:q.m)if(m){Y.push_back(m);Y.push_back(active&~m);}for(int i=0;i<16;i++)if(target[i])for(int j=0;j<i;j++)if(target[j])Y.push_back(bit(i)|bit(j));sort(Y.begin(),Y.end());Y.erase(unique(Y.begin(),Y.end()),Y.end());
  vector<pair<int,int>>priority;for(int m:Y){int v=0;for(int z=m;z;z&=z-1)v-=target[__builtin_ctz(z)];for(auto&gz:G){int mm=0;for(int q:gz.m)mm=max(mm,pc(m&q));v+=gz.q*mm;}priority.push_back({v,m});}sort(priority.begin(),priority.end());Y.clear();for(int i=0;i<min<int>(32,priority.size());i++)Y.push_back(priority[i].second);
  cap.assign(g+1,vector<short>(Y.size()));for(int j=g-1;j>=0;j--){cap[j]=cap[j+1];for(int q=0;q<Y.size();q++){int m=0;for(int h:G[j].m)m=max(m,pc(h&Y[q]));cap[j][q]+=m*G[j].q;}}
  no.resize(g+1);result=run(0,target);
 }
 bool result=false;bool run(int j,const CV&d){if(nodes>=lim){open=true;return true;}nodes++;for(int i=0;i<16;i++)if(d[i]>mx[j][i])return false;
  int need=accumulate(d.begin(),d.end(),0);if(!need)return true;if(j==G.size())return false;for(int h=0;h<Y.size();h++){int v=0;for(int z=Y[h];z;z&=z-1)v+=d[__builtin_ctz(z)];if(v>cap[j][h])return false;}
  U key=0;for(int i=0;i<16;i++)key|=U(d[i])<<(i*3);if(no[j].count(key))return false;vector<pair<int,int>>ord;int id=0;for(auto &v:G[j].op){int sc=0;for(int i=0;i<16;i++)sc+=min<int>(d[i],v[i])*(3+2*d[i]+(mx[j][i]==d[i]?6:0));ord.push_back({-sc,id++});}sort(ord.begin(),ord.end());
  for(auto[_,k]:ord){CV b;for(int i=0;i<16;i++)b[i]=max(0,int(d[i])-G[j].op[k][i]);if(run(j+1,b))return true;}no[j].insert(key);return false;}
};
int main(int ac,char**av){string pre=av[1];for(int x=1;x<128;x++)if(pc(x)<=3)id[x]=V.size(),V.push_back(x);int pi=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int c=b+1;c<7;c++){int T=bit(a)|bit(b)|bit(c);array<int,3>tr{a,b,c};vector<int>out;for(int u=0;u<7;u++)if(!(T>>u&1))out.push_back(u);for(int j=0;j<3;j++)for(int x=0;x<16;x++){int v=bit(tr[j]);for(int t=0;t<4;t++)if(x>>t&1)v|=bit(out[t]);if(pc(v)>3)v^=127;sheet[pi][j][x]=id[v];}pi++;}assert(pi==35);
 {ifstream f("nonedge.bin",ios::binary);U z;while(f.read((char*)&z,8))A.push_back(z);}{ifstream f(pre+".graphs");int g,m,e,o,n;while(f>>g>>m>>e>>o>>n){D.emplace_back();for(int&x:D.back())f>>x;}}
 map<int,int>marks;{ifstream f(av[4]);int g,p,a,b,c;while(f>>g>>p>>a>>b>>c)marks[g]=p;}int limit=atoi(av[5]),mode=ac>6?atoi(av[6]):0;
 ifstream f(av[2]);ofstream ou(av[3]);int g,o,n,total=0,kept=0,cut=0;long long nodes=0,unk=0,probes=0;while(f>>g>>o>>n){C c{g,o};for(int i=0;i<n;i++){int t,m,s;f>>t>>m>>s;c.t.push_back(t);c.q.push_back(m);c.js.emplace_back(s);}for(auto&q:c.js)for(int&j:q)f>>j;int mark=marks.at(g);bool good=1;total++;
 for(int sh=0;good&&sh<3;sh++){S test(c,mark,sh,limit);nodes+=test.nodes;unk+=test.open;if(!test.result)good=0;
  if(!good||!mode)continue;for(int t=0;t<n;t++){map<int,vector<int>>bin;for(int j:c.js[t]){int u=0;for(int i=0;i<16;i++)if(A[j]>>sheet[mark][sh][i]&1)u|=bit(i);bin[u].push_back(j);}if(bin.size()<2)continue;vector<int>vs;
   for(auto&[v,js]:bin){S test(c,mark,sh,limit,t,v);probes++;nodes+=test.nodes;unk+=test.open;if(test.result)vs.insert(vs.end(),js.begin(),js.end());else cut+=js.size();}sort(vs.begin(),vs.end());if(vs.empty()){good=0;break;}c.js[t].swap(vs);}}
 if(!good)continue;kept++;ou<<g<<' '<<o<<' '<<n;for(int j=0;j<n;j++)ou<<' '<<c.t[j]<<' '<<c.q[j]<<' '<<c.js[j].size();for(auto&v:c.js)for(int j:v)ou<<' '<<j;ou<<endl;}
 cout<<"TOTAL "<<total<<" -> "<<kept<<" after per-sheet integer marginal tests; DFS nodes "<<nodes<<" optional interrupted (retained) "<<unk<<" forced bin probes "<<probes<<" excluded cells "<<cut<<endl;}
