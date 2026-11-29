// Research heuristic only. It never certifies a lower bound. Check emitted solutions on original 63 rows.
// Modes fix one representative nonunit using all simultaneous S7 symmetries; all other slots free.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using A=array<int,25>;uint64_t rng=712983125476897ull;U rr(){rng^=rng<<7;rng^=rng>>9;return rng;}int pc(U x){return __builtin_popcountll(x);}int fr(int n){return rr()%n;}
int main(int ac,char**av){if(ac<5)return 2;int runs=atoi(av[3]),it=atoi(av[4]);if(ac>5)rng^=strtoull(av[5],0,0);
 vector<int>points;for(int i=1;i<128;i++)if(pc(i)<=3)points.push_back(i);vector<U>h;map<U,int>ix;vector<int>id;vector<pair<string,U>>bad{{"pure",0}};
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){U m=0;for(int t=0;t<63;t++)if(pc(points[t]&((1<<i)|(1<<j)))==1)m|=1ull<<t;ix[m]=h.size();id.push_back(-1-(int)h.size());h.push_back(m);}
 ifstream bin(string(av[1])+"/nonedge.bin",ios::binary);U mask;int ci=0;vector<U>HM;
 while(bin.read((char*)&mask,8)){HM.push_back(mask);int W=0;for(int a=0;a<63;a++)if(mask>>a&1)W+=pc(points[a])==1?10:pc(points[a])==2?2:1;if(W==60)ix[mask]=h.size(),id.push_back(ci),h.push_back(mask);ci++;}assert(h.size()==462);
 ifstream all(string(av[1])+"/classes.txt");int d,w;array<int,7>v;while(all>>d>>w){for(int&x:v)all>>x;if(w!=48&&w!=46&&w!=45)continue;U m=0;for(int k=0;k<63;k++){int z=0;for(int j=0;j<7;j++)if(points[k]>>j&1)z+=v[j];if(z==d)m|=1ull<<k;}string nm=to_string(w)+"/";for(int x:v)nm+=to_string(x)+",";bad.push_back({nm,m});}
 int relax=-1;if(const char* v=getenv("RELAX_MASK")){int mask=atoi(v);relax=find(points.begin(),points.end(),mask)-points.begin();if(relax>=63)return 2;}
 auto getg=[&](U m){
  if(!m)return 0;int g0=0;for(int g=1;g<128;g++)if(pc(g)==4||pc(g)==6){
   bool ok=true;for(U x=m;x;x&=x-1)if(!(pc(points[__builtin_ctzll(x)]&g)&1)){ok=false;break;}
   if(ok){if(g0)return 0;g0=g;}
  }return g0;};
 vector<int>ga(462),gb(bad.size());for(int j=21;j<462;j++){ga[j]=getg(h[j]);assert(ga[j]);}for(int j=1;j<(int)bad.size();j++){gb[j]=getg(bad[j].second);assert(gb[j]);}
 vector<unsigned char>forbid(1<<21);set<int>badgraph{311,307,612,920,914,808};if(const char *z=getenv("EXCLUDE_GRAPHS")){stringstream g(z);int a;while(g>>a)badgraph.insert(a);}
 vector<pair<int,int>>ee;int ei[7][7];for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ei[i][j]=ei[j][i]=ee.size(),ee.emplace_back(i,j);
 ifstream gf(string(av[1])+"/six10.graphs");string gl;while(getline(gf,gl)){stringstream g(gl);int k,m;g>>k>>m;if(!badgraph.count(k))continue;array<int,7>pr{0,1,2,3,4,5,6};do{int mm=0;for(int j=0;j<21;j++)if(m>>j&1)mm|=1<<ei[pr[ee[j].first]][pr[ee[j].second]];forbid[mm]=1;}while(next_permutation(pr.begin(),pr.end()));}
 vector<vector<int>>row(63);for(int j=0;j<(int)h.size();j++)for(U x=h[j];x;x&=x-1)row[__builtin_ctzll(x)].push_back(j);
 vector<A>seeds;ifstream nf(av[2]);string l;while(getline(nf,l)){stringstream s(l);int g,o,e,z;s>>g>>o>>e;A a;int k=0;for(int j=0;j<21;j++)if(e>>j&1)a[k++]=j;while(s>>z)a[k++]=ix.at(HM.at(z));if(k==25)seeds.push_back(a);}
 std::ofstream near1,near2;if(const char* p=getenv("SAVE_NEAR")){near1.open(string(p)+"1");near2.open(string(p)+"2");}set<vector<int>>saved;vector<int>fixedid;for(auto &x:bad){int k=find(HM.begin(),HM.end(),x.second)-HM.begin();fixedid.push_back(k);}vector<vector<pair<int,A>>>pool(bad.size());vector<int>glob(bad.size(),100),hist(65);int total=0;long long steps=0;
 auto permutation=[&](A a){array<int,7>p{0,1,2,3,4,5,6};for(int i=6;i>0;i--)swap(p[i],p[fr(i+1)]);array<int,63>dest;
  for(int j=0;j<63;j++){int m=0;for(int i=0;i<7;i++)if(points[j]>>i&1)m|=1<<p[i];dest[j]=lower_bound(points.begin(),points.end(),m)-points.begin();}
  for(int &q:a){U b=0;for(U z=h[q];z;z&=z-1)b|=1ull<<dest[__builtin_ctzll(z)];q=ix.at(b);}return a;};
 for(int run=0;run<runs;run++){int mode=run%bad.size(),N=25-(mode!=0),maxcuts=getenv("MAX_CUTS")?atoi(getenv("MAX_CUTS")):(relax<0?(mode?16:15):19);A a{};array<int,63>cov{},wt{};wt.fill(1);array<int,462>mul{},tab{};array<int,128>gm{};if(mode)gm[gb[mode]]++;
  int Cm=0;auto upd=[&](int j,int k){if(j<21)Cm^=1<<j;mul[j]+=k;gm[ga[j]]+=k;for(U z=h[j];z;z&=z-1)cov[__builtin_ctzll(z)]+=k;};
  if(!pool[mode].empty()&&fr(5))a=pool[mode][fr(pool[mode].size())].second;
  else if(!seeds.empty()&&fr(5)){a=permutation(seeds[fr(seeds.size())]);for(int i=24;i>0;i--)swap(a[i],a[fr(i+1)]);}
  else for(int i=0;i<N;i++)a[i]=fr(h.size());
  int ne=0;for(int i=0;i<N;i++){if(fr(25)==0)a[i]=fr(h.size());while((a[i]<21&&(mul[a[i]]||ne>=maxcuts))||(ga[a[i]]&&gm[ga[a[i]]]>=2))a[i]=21+fr(441);upd(a[i],1);ne+=a[i]<21;}
  for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;
  int best=10000,nidle=0;A ab=a;
  for(int at=0;at<it;at++,steps++){U b=0,equ=0,bs[5]{};int ob=0;for(int i=0;i<63;i++){U b0=1ull<<i;int need=10-(i==relax);if(cov[i]<need)b|=b0,ob+=need-cov[i];else if(cov[i]==need)equ|=b0;for(int g=0;g<5;g++)if(wt[i]>>g&1)bs[g]|=b0;}
   if(!ob){array<int,63>original{};for(int q=0;q<N;q++)for(int i=0;i<63;i++)original[i]+=h[a[q]]>>i&1;for(int i=0;i<63;i++)original[i]+=bad[mode].second>>i&1;for(int i=0;i<63;i++)assert(original[i]>=10-(i==relax));cout<<"WITNESS relaxed_mask "<<(relax<0?-1:points[relax])<<" mode "<<bad[mode].first<<" fixedmask "<<bad[mode].second<<" columns";for(int j=0;j<N;j++)cout<<' '<<id[a[j]];cout<<"\nCOUNTS";for(int x:original)cout<<' '<<x;cout<<endl;return 0;}
   if(forbid[Cm])ob+=5;
   if(ob<=2 && near1.is_open()){
       vector<int>vv;int cm=0;for(int j=0;j<N;j++)if(a[j]<21)cm|=1<<a[j];else vv.push_back(id[a[j]]);
       if(mode)vv.push_back(fixedid[mode]);sort(vv.begin(),vv.end());vv.insert(vv.begin(),cm);if(saved.insert(vv).second){auto &out=ob==1?near1:near2;out<<-1<<' '<<mode;for(int x:vv)out<<' '<<x;out<<endl;}
   }
   if(ob<best){best=ob;ab=a;nidle=0;if(ob<glob[mode]){glob[mode]=ob;cout<<"closest "<<ob<<" mode "<<bad[mode].first<<" cuts "<<ne<<" run "<<run<<" steps "<<steps<<endl;}}else nidle++;
   if(nidle>110+fr(110)){if(fr(4))a=ab;ne=0;Cm=0;cov.fill(0);mul.fill(0);gm.fill(0);if(mode)gm[gb[mode]]++;for(U z=bad[mode].second;z;z&=z-1)cov[__builtin_ctzll(z)]++;for(int j=0;j<N;j++){if(!fr(7))a[j]=fr(462);while((a[j]<21&&(mul[a[j]]||ne>=maxcuts))||(ga[a[j]]&&gm[ga[a[j]]]>=2))a[j]=21+fr(441);upd(a[j],1);ne+=a[j]<21;}wt.fill(1);nidle=0;continue;}
   if(at%12==8){for(U z=b;z;z&=z-1){int i=__builtin_ctzll(z);wt[i]=min(30,wt[i]+1);}if(!fr(30))for(int&x:wt)x=max(1,x/2);}
   U z=b;int st=fr(pc(z));while(st--)z&=z-1;int r=__builtin_ctzll(z);auto wg=[&](U m){return pc(m&bs[0])+2*pc(m&bs[1])+4*pc(m&bs[2])+8*pc(m&bs[3])+16*pc(m&bs[4]);};
   int bj=-1,bv=-1,bscore=-1000,ties=0;bool full=!fr(8);int digs=full?N:4+fr(5);for(int k=0;k<digs;k++){int j=full?k:fr(N),old=a[j],base=wg((b|equ)&h[old]);U targets=b|(equ&h[old]);
    for(int q:row[r]){if(q==old||(ga[q]&&ga[q]!=ga[old]&&gm[ga[q]]>=2)||q<21&&(mul[q]||ne>=maxcuts&&old>=21))continue;int mc=Cm^(old<21?1<<old:0)^(q<21?1<<q:0);if(forbid[mc]&&!forbid[Cm])continue;int g=wg(h[q]&targets)-base+4*(int(forbid[Cm])-int(forbid[mc]));if(tab[q]>at&&g<=0)continue;if(g>bscore){bj=j;bv=q;bscore=g;ties=1;}else if(g==bscore&&fr(++ties)==0){bj=j;bv=q;}}
   }
   if(bj<0||!fr(90)){bj=fr(N);do bv=row[r][fr(row[r].size())];while((bv<21&&(mul[bv]||ne>=maxcuts&&a[bj]>=21))||(ga[bv]&&ga[bv]!=ga[a[bj]]&&gm[ga[bv]]>=2)||(!forbid[Cm]&&forbid[Cm^(a[bj]<21?1<<a[bj]:0)^(bv<21?1<<bv:0)]));}
   int old=a[bj];tab[old]=at+3+fr(9);ne+=(bv<21)-(old<21);upd(old,-1);upd(bv,1);a[bj]=bv;
  }
  auto &p=pool[mode];if(p.size()<60||best<=p.back().first){p.emplace_back(best,ab);stable_sort(p.begin(),p.end(),[](auto&x,auto&y){return x.first<y.first;});if(p.size()>60)p.erase(p.begin()+45+fr(16));}
  hist[best]++;if((run+1)%2500==0){cout<<"runs "<<run+1<<" global";for(int g:glob)cout<<' '<<g;cout<<endl;}
 }cout<<"NO witness in this finite heuristic run, not a lower bound; steps="<<steps<<" minima";for(auto v:glob)cout<<' '<<v;cout<<endl;}
