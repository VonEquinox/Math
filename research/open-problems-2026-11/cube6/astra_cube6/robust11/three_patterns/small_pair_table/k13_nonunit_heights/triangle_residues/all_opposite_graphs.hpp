// Universal exact catalogue of d=0,...,7 undirected multigraphs on seven named vertices.
// Binary cycle normalization by the seven stars is invertible together with the true integer degrees.
namespace BXTab{
using V=std::pair<unsigned,unsigned long long>;std::vector<V>tab[32768];int oldn=-1;I7 de{};long long all=0,asks=0,matches=0;unsigned zzdeg;
unsigned Dcode(I7 const&x){unsigned r=0;for(int i=0;i<7;i++){assert(0<=x[i]&&x[i]<=8);r|=unsigned(x[i])<<(4*i);}return r;}
void en(int at,int lo,unsigned R,unsigned cycle,unsigned long long pack){if(at==cnt[3]){for(int i=0;i<7;i++)assert(__builtin_popcount(cycle&BX::star[i])%2==0);assert((cycle>>6)<32768);tab[cycle>>6].push_back({Dcode(de),pack});all++;return;}for(int e=lo;e<21;e++){int a=edgeP[e][0],b=edgeP[e][1];de[a]++;de[b]++;unsigned bit=1u<<e;en(at+1,e,R^bit,cycle^bit^BX::star[a]^BX::star[b],pack*32+(e+1));de[b]--;de[a]--;}}
void make(){if(oldn==cnt[3])return;oldn=cnt[3];all=0;for(auto&s:tab)s.clear();en(0,0,0,0,0);long long ch=1;for(int j=1;j<=cnt[3];j++)ch=ch*(20+j)/j;assert(all==ch);for(auto&s:tab)std::sort(s.begin(),s.end());}
void run(I7 const&m,std::vector<int>const&E){XG::prep();BX::ybank();make();if(!BX::hitR||BX::oldR!=Rem||BX::ok0!=k){BX::hitR=true;BX::ok0=k;BX::oldR=Rem;BX::rembase=(k%2?BX::A:0);for(int t=0;t<35;t++)if(Rem[t]%2)BX::rembase^=BX::incident[t];}
 I7 dg{};int mass=0;for(int i=0;i<7;i++){dg[i]=m[i]-ui[i];if(dg[i]<0||dg[i]>cnt[3]||m[i]>wi[i]-ei[i])return;mass+=dg[i];}if(mass!=2*cnt[3])return;unsigned code=Dcode(dg),k0=BX::rembase;for(int r:E)k0^=BX::F[r];for(int r:exrows)k0^=BX::F[r];
 for(unsigned y:BX::YY){unsigned C=k0^y;bool ok=true;for(int i=0;i<7;i++)if(__builtin_popcount(C&BX::star[i])%2){ok=false;break;}if(!ok)continue;asks++;auto&s=tab[C>>6];for(auto it=std::lower_bound(s.begin(),s.end(),V(code,0));it!=s.end()&&it->first==code;++it){matches++;auto p=it->second;for(int n=cnt[3]-1;n>=0;n--){XG::edges[n]=(p&31)-1;assert(XG::edges[n]>=0&&XG::edges[n]<21);p>>=5;}assert(!p);XG::left=ui;XG::avail=Rem;XG::owner(0,0,E);if(got)return;}}}
}
