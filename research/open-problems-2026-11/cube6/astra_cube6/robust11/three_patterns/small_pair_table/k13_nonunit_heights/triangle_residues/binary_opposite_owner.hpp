// Inside FastOwner::DI following dori(). Select opposite D edges by a true binary syndrome
// before the ternary 41 possibilities. Every emitted leaf is passed to the original physical test.
namespace BX{
constexpr unsigned A=(1u<<21)-1;unsigned F[462]{},incident[35]{},cut[35]{},star[7]{},opp[35][7]{};bool ready=false;std::vector<unsigned> YY;std::vector<int> oldY;bool hitY=false;I35 oldR{};bool hitR=false;int ok0=0;unsigned rembase;long long seen=0,filter=0,ends=0;
void prep(){if(ready)return;ready=true;
 for(int e=0;e<21;e++){for(int i:edgeP[e])star[i]|=1u<<e;for(int r=0;r<462;r++)if(Joint::F[r][e]%2)F[r]|=1u<<e;}
 for(int t=0;t<35;t++){for(int i:tc[t]){incident[t]|=star[i];cut[t]^=star[i];}for(int i:tc[t]){int x=-1,y=-1;for(int j:tc[t])if(i!=j)(x<0?x:y)=j;opp[t][i]=1u<<ep[x][y];assert((F[r3[t][i]]^incident[t])==(cut[t]^star[i]^opp[t][i]));}}}
void ybank(){if(hitY&&zz==oldY)return;hitY=true;oldY=zz;YY={0};for(int t:zz){std::vector<unsigned> v;for(auto s:YY)for(int i=0;i<4;i++)v.push_back(s^F[ff[t][i]]);std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());YY.swap(v);}}
void sparse(Deck const&xs,int at,int lo,I7&lm,unsigned need,std::vector<int>const&E){
 int rm=cnt[3]-at,m=__builtin_popcount(need);if(m>rm||(rm-m)%2)return;
 if(!rm){assert(need==0);ends++;dori(xs,at,0,lm,E);return;}
 unsigned allowed=0;for(int j=at;j<cnt[3];j++){int t=xs[j];bool can=false;for(int i:tc[t])if(lm[i]&&(j!=at||i>=lo)){can=true;allowed|=opp[t][i];}if(!can)return;}
 if(need&~allowed)return;
 int t=xs[at];for(int i:tc[t])if(i>=lo&&lm[i]){unsigned bit=opp[t][i];if(m==rm&&!(bit&need))continue;lm[i]--;rrD.push_back(r3[t][i]);sparse(xs,at+1,at+1<cnt[3]&&t==xs[at+1]?i:0,lm,need^bit,E);rrD.pop_back();lm[i]++;if(got)return;}}
void start(Deck const&xs,I7&lm,std::vector<int>const&E){if(zz.size()>4){dori(xs,0,0,lm,E);return;}prep();ybank();if(!hitR||oldR!=Rem||ok0!=k){hitR=true;ok0=k;oldR=Rem;rembase=(k%2?A:0);for(int t=0;t<35;t++)if(Rem[t]%2)rembase^=incident[t];}
 unsigned v=rembase;for(int r:E)v^=F[r];for(int r:exrows)v^=F[r];for(int i=0;i<7;i++)if(lm[i]%2)v^=star[i];for(int j=0;j<cnt[3];j++)v^=cut[(int)xs[j]];
 for(unsigned m:YY){seen++;unsigned q=v^m;int c=__builtin_popcount(q);if(c>cnt[3]||(cnt[3]-c)%2)continue;filter++;sparse(xs,0,0,lm,q,E);if(got)return;}}
}
