// Transitive-bin conditioning and actual six Hamming-layer excess spectra for the
// full coordinate star. Symmetry permits requiring one arbitrary column of any
// selected TRANSITIVE orbit, but never two arbitrarily unrelated columns.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using Bits=bitset<512>;int pc(U q){return __builtin_popcountll(q);}struct C{int g,o;vector<int>q,t;vector<vector<int>>js;};vector<U>A,L(7),F;vector<int>V,R,D;map<U,int>AV;map<int,vector<int>>OR;struct Dir{U v;int dl,lo=0,hi=0;};vector<Dir>dirs;vector<array<U,256>>tmp;vector<array<int,63>>gps;vector<vector<unsigned char>>tab;vector<int>loc;vector<vector<unsigned char>>per;
int main(int ac,char**av){if(ac<5)return 2;ifstream ff("nonedge.bin",ios::binary);U z;while(ff.read((char*)&z,8))AV[z]=A.size(),A.push_back(z);
 ifstream kk(av[4]);int G,slots,K,nb;kk>>G>>slots>>K>>nb;vector<int>need(K);for(int&i:need)kk>>i;L.assign(K,0);for(U&v:L)kk>>v;
 vector<int>reps;for(int t=0;t<nb;t++){int w,n,h;kk>>w>>n;for(int i=0;i<K;i++)kk>>h;vector<int>v(n);for(int&j:v)kk>>j;sort(v.begin(),v.end());reps.push_back(v[0]);for(int j:v)OR[j]=v;}
 ifstream gg("six7.graphs");int g,m,e,or0,n,full=0;while(gg>>g>>m>>e>>or0>>n){vector<int>d(63);for(int &v:d)gg>>v;if(g==G)D=d,full=m;}
 for(int i=0;i<K;i++){int d=0;for(int j=0;j<63;j++)if(L[i]>>j&1)d+=D[j];assert(d==need[i]);}
 int ix[128];for(int x=1;x<128;x++)if(pc(x)<=3){ix[x]=V.size();V.push_back(x);}array<int,7>op={0,1,2,3,4,5,6};vector<pair<int,int>>ee;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ee.emplace_back(i,j);
 vector<int>maps;do{int em=0;for(int e=0;e<21;e++)if(full>>e&1){auto [i,j]=ee[e];i=op[i];j=op[j];if(i>j)swap(i,j);em|=1<<distance(ee.begin(),find(ee.begin(),ee.end(),make_pair(i,j)));}if(em!=full)continue;array<int,63>im;for(int i=0;i<63;i++){int y=0;for(int j=0;j<7;j++)if(V[i]>>j&1)y|=1<<op[j];im[i]=ix[y];}gps.push_back(im);}while(next_permutation(op.begin(),op.end()));
 set<U>uni; U ALL=(1ULL<<63)-1;auto add=[&](U a){if(a&&a!=ALL)uni.insert(a);};vector<U>base;for(int l=0;l<K;l++)base.push_back(L[l]);if(K<=11){for(int m=1;m<(1<<K);m++){U r=0;for(int i=0;i<K;i++)if(m>>i&1)r|=L[i];base.push_back(r);}}else{for(int i=0;i<K;i++)for(int j=0;j<i;j++)base.push_back(L[i]|L[j]);base.push_back(ALL);}
 set<U>seed;for(int m=1;m<128;m++){bool canon=true;if(pc(m)<=3){int j=ix[m];for(auto&im:gps)if(im[j]<j){canon=false;break;}}else if(m!=127){int j=ix[127^m];for(auto&im:gps)if(im[j]<j){canon=false;break;}}if(!canon)continue;
 for(int d=0;d<=3;d++){U eq=0,ge=0,pa=0;for(int i=0;i<63;i++){int h=pc(V[i]&m);if(h==d)eq|=1ULL<<i;if(h>=d)ge|=1ULL<<i;if((h&1)==(d&1))pa|=1ULL<<i;}seed.insert(eq);seed.insert(ge);seed.insert(pa);}}
 for(U u:seed)for(U w:base)add(u&w);for(int j:reps){add(A[j]);add(ALL^A[j]);for(U r:L){add(r&A[j]);add(r&~A[j]);}} for(U a:uni){Dir q{a,0};for(int i=0;i<63;i++)if(a>>i&1)q.dl+=D[i];for(int l=0;l<K;l++){if((a&L[l])==L[l])q.lo|=1<<l;if(a&L[l])q.hi|=1<<l;}dirs.push_back(q);}ifstream f(av[1]);ofstream fo(av[2]);vector<C>cs;set<int>use;int o;while(f>>g>>o>>n){assert(g==G);C c{g,o};for(int t=0;t<n;t++){int v,h,s;f>>v>>h>>s;c.t.push_back(v);c.q.push_back(h);c.js.emplace_back(s);}for(auto&v:c.js)for(int&j:v)f>>j,use.insert(j);cs.push_back(move(c));}
 loc.resize(A.size());for(int j:use){loc[j]=tab.size();vector<unsigned char>r;for(auto&q:dirs)r.push_back(pc(q.v&A[j]));tab.push_back(move(r));}
 map<vector<int>,int>pool;vector<vector<int>>mem;set<vector<int>>sg;for(auto&c:cs)for(auto js:c.js){sort(js.begin(),js.end());sg.insert(js);}
 struct Sig{unsigned long long opts;int mi,ma;};vector<vector<Sig>>tb;vector<bool>tr;for(auto js:sg){pool[js]=tb.size();tr.push_back(js==OR[js[0]]);vector<Sig>v;for(int f=0;f<dirs.size();f++){U opts=0;for(int j:js)opts|=1ULL<<tab[loc[j]][f];v.push_back({opts,__builtin_ctzll(opts),63-__builtin_clzll(opts)});}tb.push_back(move(v));}
 int kept=0;long long tests=0;for(auto&c:cs){vector<int>E(K,0);for(int l=0;l<K;l++){for(int i=0;i<63;i++)if(L[l]>>i&1)E[l]-=D[i];for(int t=0;t<c.q.size();t++){int f=pc(A[c.js[t][0]]&L[l]);for(int j:c.js[t])assert(f==pc(A[j]&L[l]));E[l]+=c.q[t]*f;}assert(E[l]>=0);}vector<int>ii;bool alltr=true;for(auto js:c.js){sort(js.begin(),js.end());ii.push_back(pool.at(js));alltr&=tr[ii.back()];}bool ok=true;
 for(int f=0;f<dirs.size()&&ok;f++){auto dr=dirs[f];int low=dr.dl,up=dr.dl,mi=0,ma=0,wig=0;for(int l=0;l<K;l++){if(dr.lo>>l&1)low+=E[l];if(dr.hi>>l&1)up+=E[l];}for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];mi+=s.mi*c.q[t];ma+=s.ma*c.q[t];if(alltr)wig=max(wig,s.ma-s.mi);}
  // If each group is transitive + all groups symmetry invariant, a worst member
  // of any chosen group can be used in some valid conjugate of a putative cover.
  tests++;if(mi+wig>up||ma-wig<low){ok=false;break;}
  if(ma-mi>60)continue;U dt=0;for(int s=max(0,low-mi);s<=min(60,up-mi);s++)dt|=1ULL<<s;vector<U>prefix(ii.size()+1),suf(ii.size()+1);prefix[0]=1;
  auto pow0=[&](U z,U b,int n){while(n--){U next=0;for(U u=b;u;u&=u-1)next|=z<<__builtin_ctzll(u);z=next;}return z;};
  for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];prefix[t+1]=pow0(prefix[t],s.opts>>s.mi,c.q[t]);}if(!(dt&prefix.back())){ok=false;break;}if(!alltr)continue;
  for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];if(s.mi==s.ma)continue;U oth=pow0(prefix[t],s.opts>>s.mi,c.q[t]-1);for(int r=t+1;r<ii.size();r++){auto q=tb[ii[r]][f];oth=pow0(oth,q.opts>>q.mi,c.q[r]);}
   for(U u=s.opts>>s.mi;u;u&=u-1)if(!((oth<<__builtin_ctzll(u))&dt)){ok=false;break;}if(!ok)break;}
 }if(!ok)continue;kept++;fo<<c.g<<' '<<c.o<<' '<<c.q.size();for(int t=0;t<c.q.size();t++)fo<<' '<<c.t[t]<<' '<<c.q[t]<<' '<<c.js[t].size();for(auto&v:c.js)for(int j:v)fo<<' '<<j;fo<<endl;}
 cout<<"TOTAL "<<cs.size()<<" -> "<<kept<<" regional histograms; tested "<<tests<<" exact row masses; "<<sg.size()<<" bin shapes of which "<<count(tr.begin(),tr.end(),true)<<" complete transitive graph-stabilizer orbits; geometric directions "<<dirs.size()<<endl;}
