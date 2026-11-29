// Given actual raw mark positions, exact 41 zero counts, actual oriented32 and candidate q, test all p multigraphs and all labelled true 41 phase signatures. The other 311 directed and all 2111 rows are unknown.
namespace Switch{
using W=uint32_t;using Z=std::unordered_set<W>;W center[7],pay[7][7],cmask=0,base=0;bool initialized=false;long long tests=0,reject=0,payjoins=0;
std::unordered_map<W,std::vector<std::pair<W,W>>> pg[5];bool dready[5]{};std::map<W,Z> bank;std::vector<std::pair<W,W>> stars;
W code(I7 const&a){W q=0;for(int i=0;i<7;i++){assert(a[i]>=0&&a[i]<16);q|=W(a[i])<<(4*i);}return q;}
void pgen(int tot,int rem,int lo,I7&dg,W active,W odd){if(!rem){pg[tot][code(dg)].push_back({active,odd});return;}for(int j=lo;j<21;j++){auto e=edgeP[j];dg[e[0]]++;dg[e[1]]++;pgen(tot,rem-1,j,dg,active|(W(1)<<j),odd^(W(1)<<j));dg[e[0]]--;dg[e[1]]--;}}
void init(){if(initialized)return;initialized=true;for(int i=0;i<7;i++){center[i]=0;for(int j=0;j<7;j++)if(i!=j)center[i]^=W(1)<<ep[i][j];}for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j)pay[i][j]=center[j]^(W(1)<<ep[i][j]);bank[0].insert(0);}
Z const& side(I7 const&v){W key=code(v);auto it=bank.find(key);if(it!=bank.end())return it->second;auto w=v;int i=0;while(!w[i])i++;w[i]--;auto&s0=side(w);for(W s:s0)for(int j=0;j<7;j++)if(j!=i)bank[key].insert(s^pay[i][j]);return bank.at(key);}
std::pair<I7,I7> halves(I7 const&ns){I7 l{},r{};int tot=std::accumulate(ns.begin(),ns.end(),0),a=0;for(int i=0;i<7;i++)for(int k=0;k<ns[i];k++)if(a++<tot/2)l[i]++;else r[i]++;return {l,r};}
void setup(){init();cmask=0;base=0;if(P>4||b>8)return;if(!dready[P]){I7 a{};pgen(P,P,0,a,0,0);dready[P]=true;}
 for(int t=0;t<35;t++)if(trem[t]&1){for(int e:te[t])base^=W(1)<<e;}for(int i=0;i<7;i++)if((tdeg[i]+aa[i])&1)base^=center[i];
 if((P-(k-h)+T+b+cnt[2])%2)base^=(W(1)<<21)-1;}
W ce(int r){int i=0,j=0;while(rr[r].c[i]!=-2)i++;while(rr[r].c[j]!=-1)j++;return W(1)<<ep[i][j];}
bool pass(I7 const&pd,I7 const&n,int q){if(P>4||b>8)return true;tests++;auto it=pg[P].find(code(pd));if(it==pg[P].end()){reject++;return false;}auto[h1,h2]=halves(n);auto&l=side(h1);auto&r=side(h2);W v=base^cmask;if((k-h)%2)v^=W(1)<<q;
 for(auto[m,o]:it->second){if((m>>q)&1)continue;W target=v^o;payjoins++;if(l.size()<=r.size()){for(W z:l)if(r.count(target^z))return true;}else{for(W z:r)if(l.count(target^z))return true;}}
 reject++;return false;}
}
