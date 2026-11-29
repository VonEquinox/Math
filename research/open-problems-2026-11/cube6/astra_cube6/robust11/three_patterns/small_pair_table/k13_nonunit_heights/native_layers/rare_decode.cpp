#define main old_native_main
#include "layers.cpp"
#undef main
using U64=uint64_t;
const int M=14348907;int check[15][35],minusstep[35][3][243],ff[35][4];U64 g[35],gg[462];vector<unsigned char>dst;int TT[35];vector<pair<U64,U64>>tab;int tabY=-1, extra5=0;L leaf=0,matched=0,oriented=0,validX=0;I7 dT{};I21 coT{};I35 Target{};vector<int>zz;bool plantMode=false;vector<int>plantedZ,plantedOther;I35 plantT;bool plantedMatched=false;
int code(I35 const&a){int z=0,p=1;for(int i=0;i<15;i++){int v=0;for(int t=0;t<35;t++)v+=check[i][t]*a[t];int r=(v%3+3)%3;z+=p*r;p*=3;}return z;}
int subcode(int x,int t){return minusstep[t][0][x%243]+minusstep[t][1][x/243%243]+minusstep[t][2][x/(243*243)];}
void pre(const char* basis,const char*file){ifstream in(basis);for(auto&v:check)for(int&x:v){in>>x;assert(in&&0<=x&&x<3);}for(int j=0;j<35;j++)for(int q=0;q<3;q++)for(int x=0;x<243;x++){int out=0,z=x,m=1;for(int i=0;i<5;i++){out+=m*((z%3+3-check[5*q+i][j])%3);m*=3;z/=3;}minusstep[j][q][x]=out*(q==0?1:q==1?243:243*243);}
ifstream fin(file,ios::binary);dst.assign(istreambuf_iterator<char>(fin),{});assert(dst.size()==M||dst.size()==3*M);mt19937_64 rng(012345671);map<int,int>tidx;for(int t=0;t<35;t++)tidx[(1<<tc[t][0])|(1<<tc[t][1])|(1<<tc[t][2])]=t;
for(int om=0;om<7;om++){I7 L{};int a=0;for(int i=0;i<7;i++)if(i!=om)L[a++]=i;do{U64 w=rng();for(int m=0;m<8;m++){int s=0;for(int j=0;j<3;j++)s|=1<<L[2*j+(m>>j&1)];g[tidx.at(s)]+=__builtin_parity((unsigned)m)?-w:w;}}while(next_permutation(L.begin(),L.begin()+6));}
for(int e=0;e<21;e++){U64 sum=0;for(int t=0;t<35;t++)if(find(te[t],te[t]+3,e)!=te[t]+3)sum+=g[t];assert(sum==0);}
int ny[35]={};for(int j=0;j<462;j++){auto&r=rr[j];for(int t=0;t<35;t++)if(r.T[t])gg[j]+=g[t];if(r.type==5){int s=0;for(int i=0;i<7;i++)if(r.c[i]==0)s|=1<<i;int t=tidx.at(s);assert(gg[j]==-3*g[t]);ff[t][ny[t]++]=j;assert(code(r.T)==0);}if(r.type==6){assert(gg[j]==0&&code(r.T)==0);}if(r.type<=1)assert(gg[j]==0);}for(int n:ny)assert(n==4);}
void tabulate(int n){if(tabY==n)return;vector<pair<U64,U64>>().swap(tab);tabY=n;assert(n>=0&&n<=6);size_t nc=1;for(int j=1;j<=n;j++)nc=nc*(34+j)/j;tab.reserve(nc);auto addZ=[&](auto&&self,int j,int n,U64 h,U64 u)->void{if(!n){tab.push_back({h,u});return;}for(int k=j;k<35;k++)self(self,k,n-1,h-3*g[k],35*u+k);};addZ(addZ,0,n,0,0);assert(tab.size()==nc);sort(tab.begin(),tab.end());}
bool recover(){if(plantMode){return false;}oriented++;trone={};two={};for(int t=0;t<35;t++){for(int i:tc[t])trone[i]+=tris[t];for(int e:te[t])two[e]+=tris[t];}
 for(int i=0;i<7;i++){int v=dT[i]+15*k-8*z-trone[i];if(v<0||v%2)return false;d[i]=v/2;odeg[i]=d[i]-k+ones[i]+b;if(odeg[i]<0||odeg[i]>b)return false;}
 if(accumulate(d.begin(),d.end(),0)!=2*z)return false;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];int v=2*(d[i]+d[j])+2*z+two[e]-5*k-coT[e];if(v<0||v%6)return false;X[e]=v/6;}
 for(int i=0;i<7;i++){int a=0;for(int j=0;j<7;j++)if(j!=i)a+=X[ep[i][j]];if(a!=d[i])return false;}
 for(int t=0;t<35;t++){int s=tris[t];for(int i:tc[t])s+=d[i];for(int e:te[t])s-=2*X[e];if(s!=k+TT[t])return false;}
 validX++;return tryX();}
void orientZ(int at,int prev){if(at==(int)zz.size()){recover();return;}int t=zz[at];for(int a=(at&&zz[at-1]==t?prev:0);a<4;a++){int j=ff[t][a];selected.push_back(j);add(j,1);orientZ(at+1,a);add(j,-1);selected.pop_back();if(got)return;}}
void checkleaf(U64 key){leaf++;auto it=lower_bound(tab.begin(),tab.end(),make_pair(key,U64(0)));if(it==tab.end()||it->first!=key)return;dT={};coT={};for(int t=0;t<35;t++)if(TT[t]){for(int i:tc[t])dT[i]+=TT[t];for(int e:te[t])coT[e]+=TT[t];}for(;it!=tab.end()&&it->first==key;it++){matched++;auto u=it->second;zz.assign(tabY,0);for(int j=tabY-1;j>=0;j--){zz[j]=u%35;u/=35;}assert(!u);if(plantMode){if(zz==plantedZ&&equal(plantT.begin(),plantT.end(),TT))plantedMatched=true;continue;}
 orientZ(0,0);if(got)return;}}
inline int distance(int q,int left){return dst[dst.size()==M?q:q+(left%3)*M];}
void targets(int j,int left,int q,U64 hash){if(got||distance(q,left)>left)return;if(!left){assert(q==0);checkleaf(hash);return;}for(int t=j;t<35;t++){int v=subcode(q,t);if(distance(v,left-1)>left-1)continue;TT[t]++;targets(t,left-1,v,hash+g[t]);TT[t]--;}}
void rareframe(){seen++;I35 D=tris;U64 r=0;for(int j:selected)r+=gg[j];for(int&u:D)u-=k;targets(0,T,code(D),-r);}
void rares(int pos,vector<int>const&G){if(got)return;if(pos==(int)ord.size()){rareframe();return;}int typ=ord[pos];int lo=pos&&ord[pos-1]==typ?selected.back():-1;for(int j:fam[typ])if(j>=lo){bool take=true;for(int g:G)if(act[g][j]<j){take=false;break;}if(!take)continue;vector<int>X;for(int g:G)if(act[g][j]==j)X.push_back(g);selected.push_back(j);add(j,1);rares(pos+1,X);add(j,-1);selected.pop_back();if(got)return;}}
void controltest(){plantMode=true;mt19937 ran(192841);for(int n=0;n<=3;n++)for(int j=0;j<6;j++){int len=2+j;tabulate(n);plantedZ.clear();for(int u=0;u<n;u++)plantedZ.push_back(ran()%35);sort(plantedZ.begin(),plantedZ.end());plantT={};for(int u=0;u<len;u++)plantT[ran()%35]++;U64 h=0;for(int z:plantedZ)h-=3*g[z];for(int t=0;t<35;t++)h-=g[t]*plantT[t];plantedMatched=false;targets(0,len,code(plantT),h);assert(plantedMatched);}cout<<"PASS 24 independent joint planted exact source/ternary placements of weight 2..7 with y=0..3"<<endl;plantMode=false;}
int main(int ac,char**av){assert(ac==4||ac==5);init();pre(av[2],av[3]);if(ac==5)controltest();ifstream in(av[1]);while(in>>name>>k>>h){for(int&i:cnt)in>>i;assert(in);setup();ord.clear();for(int t:{2,4,3,0})for(int i=0;i<cnt[t];i++)ord.push_back(t);leaf=matched=oriented=validX=0;tabulate(cnt[5]);rares(0,rootG);cout<<"COMPLETE "<<name<<' '<<(got?"YES":"NO")<<" P "<<P<<" T "<<T<<" frames "<<seen<<" syndrome defects "<<leaf<<" exact-hash hits "<<matched<<" orientations 2111 "<<oriented<<" cut-graphs "<<validX<<" orientations "<<orient<<endl;}}
