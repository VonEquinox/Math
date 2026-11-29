// Transitive-bin conditioning and actual six Hamming-layer excess spectra for the
// full coordinate star. Symmetry permits requiring one arbitrary column of any
// selected TRANSITIVE orbit, but never two arbitrarily unrelated columns.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using Bits=bitset<512>;int pc(U q){return __builtin_popcountll(q);}struct C{int g,o;vector<int>q,t;vector<vector<int>>js;};vector<U>A,L(7),F;vector<int>V,R,D;map<U,int>AV;map<int,vector<int>>OR;struct Dir{U v;int dl,lo=0,hi=0;};vector<Dir>dirs;vector<array<U,256>>tmp;vector<array<int,63>>gps;vector<vector<unsigned char>>tab;vector<int>loc;vector<vector<unsigned char>>per;
int main(int ac,char**av){ifstream ff("nonedge.bin",ios::binary);U z;while(ff.read((char*)&z,8))AV[z]=A.size(),A.push_back(z);ifstream gg("six7.graphs");int g,m,e,or0,n;while(gg>>g>>m>>e>>or0>>n){vector<int>d(63);for(int &v:d)gg>>v;if(g==4)D=d;}
 int ix[128];for(int x=1;x<128;x++)if(pc(x)<=3){ix[x]=V.size();int chart=(x&1)?127^x:x;assert(!(chart&1));L[pc(chart)]|=1ull<<V.size();R.push_back(chart>>1);V.push_back(x);}array<int,6>op={0,1,2,3,4,5};do{array<int,63>i;for(int v=0;v<63;v++){int s=V[v],a=s&1;for(int k=0;k<6;k++)if(s>>(k+1)&1)a|=1<<(op[k]+1);i[v]=ix[a];}gps.push_back(i);}while(next_permutation(op.begin(),op.end()));
 // For every full S6 direction orbit we may use just one representative IF
 // groups are known transitive; the duplicate full orbits are harmless.
 set<U>uni;auto add=[&](U a){if(a&&a!=(~U(0)>>1))uni.insert(a);};int strength=ac>3?atoi(av[3]):1;
 for(int sz=1;sz<=6;sz++){int s=(1<<sz)-1;for(int lv=0;lv<=sz;lv++)for(int mode=0;mode<3;mode++){
  U o=0;for(int i=0;i<63;i++){int cnt=pc(R[i]&s);if(mode==0?cnt==lv:mode==1?cnt<=lv:cnt>=lv)o|=1ULL<<i;}
  for(int h=1;h<64;h++){U b=0;for(int t=1;t<=6;t++)if(h>>(t-1)&1)b|=L[t];add(o&b);}}
  U odd=0;for(int i=0;i<63;i++)if(pc(R[i]&s)%2)odd|=1ULL<<i;for(int h=1;h<64;h++){U b=0;for(int t=1;t<=6;t++)if(h>>(t-1)&1)b|=L[t];add(odd&b);}
 }
 if(strength>=1){ // 2 marked blocks (representatives), signed/Chernoff-event support.
  for(int a=1;a<=4;a++)for(int b=1;b<=6-a;b++){int S=(1<<a)-1,T=((1<<b)-1)<<a;for(int i0=0;i0<=a;i0++)for(int j0=0;j0<=b;j0++){U b0=0;for(int i=0;i<63;i++)if(pc(R[i]&S)==i0&&pc(R[i]&T)==j0)b0|=1ull<<i;add(b0);for(int l=1;l<=6;l++)add(b0&L[l]);}}
 }
 if(strength>=2){ // Each S6-invariant row-price may be conditioned on one chosen canonical plane.
  set<U>seen;for(int j=0;j<min<int>(441,A.size());j++){if(seen.count(A[j]))continue;for(auto&p:gps){U m=0;for(U x=A[j];x;x&=x-1)m|=1ULL<<p[__builtin_ctzll(x)];seen.insert(m);}for(int h=1;h<64;h++){U b=0;for(int t=1;t<=6;t++)if(h>>(t-1)&1)b|=L[t];add(A[j]&b);}}
 }
 for(U a:uni){Dir q{a,0};for(int i=0;i<63;i++)if(a>>i&1)q.dl+=D[i];for(int l=1;l<=6;l++){if((a&L[l])==L[l])q.lo|=1<<l;if(a&L[l])q.hi|=1<<l;}dirs.push_back(q);}ifstream f(av[1]);ofstream fo(av[2]);vector<C>cs;set<int>use;int o;while(f>>g>>o>>n){assert(g==4);C c{g,o};for(int t=0;t<n;t++){int v,h,s;f>>v>>h>>s;c.t.push_back(v);c.q.push_back(h);c.js.emplace_back(s);}for(auto&v:c.js)for(int&j:v)f>>j,use.insert(j);cs.push_back(move(c));}
 for(int j:use)if(!OR.count(j)){set<int>orb;for(auto&p:gps){U a=0;for(U v=A[j];v;v&=v-1)a|=1ULL<<p[__builtin_ctzll(v)];orb.insert(AV.at(a));}vector<int>x(orb.begin(),orb.end());for(int j:orb)OR[j]=x;}
 loc.resize(A.size());for(int j:use){loc[j]=tab.size();vector<unsigned char>r;for(auto&q:dirs)r.push_back(pc(q.v&A[j]));tab.push_back(move(r));}
 map<vector<int>,int>pool;vector<vector<int>>mem;set<vector<int>>sg;for(auto&c:cs)for(auto js:c.js){sort(js.begin(),js.end());sg.insert(js);}
 struct Sig{unsigned long long opts;int mi,ma;};vector<vector<Sig>>tb;vector<bool>tr;for(auto js:sg){pool[js]=tb.size();tr.push_back(js==OR[js[0]]);vector<Sig>v;for(int f=0;f<dirs.size();f++){U opts=0;for(int j:js)opts|=1ULL<<tab[loc[j]][f];v.push_back({opts,__builtin_ctzll(opts),63-__builtin_clzll(opts)});}tb.push_back(move(v));}
 int kept=0;long long tests=0;for(auto&c:cs){int E[7]{};for(int l=1;l<=6;l++){for(int i=0;i<63;i++)if(L[l]>>i&1)E[l]-=D[i];for(int t=0;t<c.q.size();t++){int f=pc(A[c.js[t][0]]&L[l]);for(int j:c.js[t])assert(f==pc(A[j]&L[l]));E[l]+=c.q[t]*f;}assert(E[l]>=0);}vector<int>ii;bool alltr=true;for(auto js:c.js){sort(js.begin(),js.end());ii.push_back(pool.at(js));alltr&=tr[ii.back()];}bool ok=true;
 for(int f=0;f<dirs.size()&&ok;f++){auto dr=dirs[f];int low=dr.dl,up=dr.dl,mi=0,ma=0,wig=0;for(int l=1;l<=6;l++){if(dr.lo>>l&1)low+=E[l];if(dr.hi>>l&1)up+=E[l];}for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];mi+=s.mi*c.q[t];ma+=s.ma*c.q[t];if(alltr)wig=max(wig,s.ma-s.mi);}
  // If each group is transitive + all groups symmetry invariant, a worst member
  // of any chosen group can be used in some valid conjugate of a putative cover.
  tests++;if(mi+wig>up||ma-wig<low){ok=false;break;}
  if(ma-mi>60)continue;U dt=0;for(int s=max(0,low-mi);s<=min(60,up-mi);s++)dt|=1ULL<<s;vector<U>prefix(ii.size()+1),suf(ii.size()+1);prefix[0]=1;
  auto pow0=[&](U z,U b,int n){while(n--){U next=0;for(U u=b;u;u&=u-1)next|=z<<__builtin_ctzll(u);z=next;}return z;};
  for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];prefix[t+1]=pow0(prefix[t],s.opts>>s.mi,c.q[t]);}if(!(dt&prefix.back())){ok=false;break;}if(!alltr)continue;
  for(int t=0;t<ii.size();t++){auto s=tb[ii[t]][f];if(s.mi==s.ma)continue;U oth=pow0(prefix[t],s.opts>>s.mi,c.q[t]-1);for(int r=t+1;r<ii.size();r++){auto q=tb[ii[r]][f];oth=pow0(oth,q.opts>>q.mi,c.q[r]);}
   for(U u=s.opts>>s.mi;u;u&=u-1)if(!((oth<<__builtin_ctzll(u))&dt)){ok=false;break;}if(!ok)break;}
 }if(!ok)continue;kept++;fo<<c.g<<' '<<c.o<<' '<<c.q.size();for(int t=0;t<c.q.size();t++)fo<<' '<<c.t[t]<<' '<<c.q[t]<<' '<<c.js[t].size();for(auto&v:c.js)for(int j:v)fo<<' '<<j;fo<<endl;}
 cout<<"TOTAL "<<cs.size()<<" -> "<<kept<<" six-layer star subhistograms; tested "<<tests<<" exact row masses; "<<sg.size()<<" bin shapes of which "<<count(tr.begin(),tr.end(),true)<<" complete transitive S6 orbits; geometric direction representatives "<<dirs.size()<<endl;}
