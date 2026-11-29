// Exact mod-five marginal join on two halves of the true finite support W. NO symmetry is required; optionally pick each orbit's lex-smallest multiplicity vector only under exact stabilizer of W & the selected 5 rows.
namespace MITM{
using Key=uint32_t;using Z35=std::array<unsigned char,35>;using Z7=std::array<unsigned char,7>;struct Pat{Z35 w{};Z7 d{};int s=0,h=0;};using Vec=std::vector<Pat>;
Vec v[2];std::unordered_map<int,std::vector<int>> right;int sub[125][125];std::vector<int>Tp[2];I35 last{};int lastNeed=-1;bool set=false;long long jobs=0,pairs=0,cycles=0,keep=0;
int code(int i,int j,int k){return (i%5+5)%5 +5*((j%5+5)%5)+25*((k%5+5)%5);}
void init(){if(set)return;set=true;for(int i=0;i<125;i++)for(int j=0;j<125;j++)sub[i][j]=code(i%5-j%5,(i/5)%5-(j/5)%5,i/25-j/25);}
void half(int n,int j,int lim,Pat&x){if(j==(int)Tp[n].size()){x.h=code(x.d[0],x.d[1],x.d[2])+125*code(x.d[3],x.d[4],x.d[5]);v[n].push_back(x);return;}int t=Tp[n][j];int z0=std::min(W[t],lim-x.s);for(int w=0;w<=z0;w++){x.w[t]=w;half(n,j+1,lim,x);x.s++;for(int i:tc[t])x.d[i]++;}x.s-=z0+1;for(int i:tc[t])x.d[i]-=z0+1;x.w[t]=0;}
void build(int need){if(lastNeed==need&&last==W)return;lastNeed=need;last=W;init();for(int i=0;i<2;i++){Tp[i].clear();v[i].clear();}int wt[2]{},mass[2]{};std::vector<int>ix;for(int t=0;t<35;t++)if(W[t])ix.push_back(t);std::sort(ix.begin(),ix.end(),[&](int a,int b){return W[a]>W[b]||(W[a]==W[b]&&a<b);});for(int t:ix){int z=wt[0]<=wt[1]?0:1;Tp[z].push_back(t);wt[z]+=1+int(std::log2(W[t]));mass[z]+=W[t];}
 Pat a{};for(int i=0;i<2;i++)half(i,0,need,a);right.clear();for(int i=0;i<v[1].size();i++){auto const&x=v[1][i];if(x.s+mass[0]>=need)right[x.s*15625+x.h].push_back(i);}}
bool orbit(Z35 const&z,std::vector<int>const&G,std::vector<int>&H){H.clear();for(int g:G){int cmp=0;bool strong=true;for(int i=0;i<35;i++){int a=SFront::G[g][i];if(z[i]&&a!=i)strong=false;if(!cmp&&z[a]!=z[i])cmp=z[a]<z[i]?-1:1;}if(cmp<0)return false;if(strong)H.push_back(g);}return true;}
bool run(std::vector<int>const&G){int need=cnt[3]+cnt[4];if(!Fixm::active()||need>15||std::accumulate(W.begin(),W.end(),0)>29||b>8)return false;
 jobs++;Switch::setup();build(need);I7 wg{};for(int t=0;t<35;t++)for(int i:tc[t])wg[i]+=W[t];std::vector<std::pair<int,int>> targets;for(auto&pr:Switch::pg[P]){int dd[7]{};for(int i=0;i<7;i++)dd[i]= (int(pr.first>>(4*i))&15);int l=code(wg[0]+aa[0]+C0-dd[0],wg[1]+aa[1]+C0-dd[1],wg[2]+aa[2]+C0-dd[2]),r=code(wg[3]+aa[3]+C0-dd[3],wg[4]+aa[4]+C0-dd[4],wg[5]+aa[5]+C0-dd[5]);targets.emplace_back(l,r);}
 for(auto const&x:v[0]){int rem=need-x.s;if(rem<0)continue;int xu=x.h%125,xv=x.h/125;for(auto [l,r]:targets){auto it=right.find(rem*15625+sub[l][xu]+125*sub[r][xv]);if(it==right.end())continue;for(int ri:it->second){
   if(got){trem=W;tdeg=wg;return true;}pairs++;auto const&y=v[1][ri];Z35 zw{};for(int t=0;t<35;t++)zw[t]=x.w[t]+y.w[t];std::vector<int>H;if(!orbit(zw,G,H))continue;cycles++;for(int t=0;t<35;t++)trem[t]=W[t]-zw[t];for(int i=0;i<7;i++)tdeg[i]=wg[i]-x.d[i]-y.d[i];if(!SharpMark::can()||!possible(false))continue;keep++;untyped++;zdc.clear();for(int t=0;t<35;t++)if(zw[t])zdc.push_back({t,zw[t]});MT.clear();TS.clear();if(!Uncolored::colors(H))zcolour(0,cnt[4],H);
 }}}
 trem=W;tdeg=wg;return true;}
}
