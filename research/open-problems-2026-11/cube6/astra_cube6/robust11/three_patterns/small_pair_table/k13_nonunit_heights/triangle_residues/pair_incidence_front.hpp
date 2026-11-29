// Reconstruct X and test genuine owner quotas directly from 21 doubly counted edge capacities.
// No D-triple degrees, D owners, 41 direction, or ternary graph guess is made before this step.
namespace PQ {
using IT=I35;using IE=I21;using IV=I7;namespace BX=FastOwner::DI::BX;namespace Tab=FastOwner::DI::BXTab;namespace SG=FastOwner::DI::XG;
bool ready=false;int H[462][21]{},Drow[35][7],cE[21][35];std::vector<std::pair<int,int>>o;IE book{},v{},A{},sc{},base{};IV dg{},joint{},owner{},ul{},uh{},ksum{};IT avail{};int ee[12],which[21],can[12][7],eeN[12],remaining[13][7];
long long fronts=0,fixed=0,invA=0,allgraphs=0,reeligible=0,hallq=0,otr=0,mat=0,old=0;
void init_(){if(ready)return;ready=true;for(int t=0;t<35;t++)for(int r:arow[3][t])for(int i:tc[t])if(rr[r].c[i]==-2)FastOwner::DI::r3[t][i]=r;SG::prep();for(int e=0;e<21;e++)for(int t=0;t<35;t++){for(int a:tc[t])if(a==edgeP[e][0]||a==edgeP[e][1])cE[e][t]=1;for(int i=0;i<462;i++)H[i][e]+=rr[i].T[t]*cE[e][t];}for(int t=0;t<35;t++)for(int r:arow[3][t])for(int i:tc[t])if(rr[r].c[i]==-2)Drow[t][i]=r;}
void place(int j,int first){if(got)return;if(j==cnt[3]){for(int i=0;i<7;i++){if(owner[i]<ul[i])return;odeg[i]=joint[i]-owner[i];assert(0<=odeg[i]&&odeg[i]<=b);}assert(accumulate(odeg.begin(),odeg.end(),0)==2*b);
 for(int t=0;t<35;t++){int v=tris[t];for(int i:tc[t])v+=d[i];for(int e:te[t])v-=2*X[e];if(v!=k+avail[t])return;}otr++;if(tryX())mat++;return;}
 for(int i=0;i<7;i++)if(owner[i]+remaining[j][i]<ul[i])return;int e=ee[j];for(int i=first;i<7;i++){if(!can[j][i]||owner[i]>=uh[i])continue;int t=SG::third[e][i];if(!avail[t])continue;int r=Drow[t][i];owner[i]++;avail[t]--;add(r,1);selected.push_back(r);place(j+1,(j+1<cnt[3]&&ee[j+1]==e)?i:0);selected.pop_back();add(r,-1);avail[t]++;owner[i]--;if(got)return;}}
bool pointMargin(){for(int q=0;q<21;q++){int DPmin=0,DPmax=0;bool ok=true;for(int i=0;i<7;i++){int l=b+1,r=-1;int w=ksum[i]+b+((edgeP[q][0]==i||edgeP[q][1]==i)?k-h:0)-2*dg[i]-joint[i];for(int yi=0;yi<=std::min(b,joint[i]);yi++){
 int umin=std::max(ul[i],w+5*yi-P),umax=std::min({uh[i],joint[i]-yi,w+5*yi});if(umin<=umax){l=std::min(l,yi);r=yi;}}
 if(r<l){ok=false;break;}DPmin+=l;DPmax+=r;}if(ok&&DPmin<=b&&b<=DPmax)return true;}return false;}
void nodes(){fixed++;unsigned phase=0;for(int e=0;e<21;e++){if(v[e]<0||v[e]%3)return;A[e]=v[e]/3;phase|=unsigned(A[e]&1)<<e;}for(int i=0;i<7;i++)if(__builtin_popcount(phase&BX::star[i])%2)return;invA++;
 for(auto [degree,pack]:Tab::tab[phase>>6]){allgraphs++;sc={};for(int i=0;i<7;i++)dg[i]=((degree>>(4*i))&15);for(int i=cnt[3]-1;i>=0;i--){ee[i]=(pack&31)-1;pack>>=5;sc[ee[i]]++;}assert(!pack);
 d={};bool ok=true;for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];int hit=dg[i]+dg[j]-sc[e],v=A[e]-hit;if(v<0||v%2){ok=false;break;}X[e]=v/2;d[i]+=v/2;d[j]+=v/2;}if(!ok)continue;
 int sm=0,slo=0,shi=0;for(int i=0;i<7;i++){joint[i]=d[i]+ones[i]+b+cnt[3]-k-dg[i];ul[i]=std::max(0,joint[i]-b);uh[i]=std::min(joint[i],cnt[3]-dg[i]);if(ul[i]>uh[i]){ok=false;break;}sm+=joint[i];slo+=ul[i];shi+=uh[i];}if(!ok||slo>cnt[3]||shi<cnt[3])continue;assert(sm==2*b+cnt[3]);reeligible++;ksum={};
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];base[e]=pairs[e]+dg[i]+dg[j]-sc[e]+d[i]+d[j]-2*X[e]-k;ksum[i]+=base[e];ksum[j]+=base[e];}if(!pointMargin())continue;
 hallq++;for(int e=0;e<21;e++)if(sc[e]){int n=0;for(int i=0;i<7;i++)if(SG::third[e][i]>=0&&Rem[SG::third[e][i]])n++;which[e]=n;if(!n){ok=false;break;}}if(!ok)continue;
 std::sort(ee,ee+cnt[3],[](int e,int f){return which[e]!=which[f]?which[e]<which[f]:e<f;});
 for(int i=0;i<7;i++)remaining[cnt[3]][i]=0;for(int j=cnt[3]-1;j>=0;j--){int e=ee[j];for(int i=0;i<7;i++){int t=SG::third[e][i];can[j][i]=t>=0&&Rem[t]>0;remaining[j][i]=remaining[j+1][i]+can[j][i];}}avail=Rem;owner={};place(0,0);if(got)return;}}
void high(int j,int lo){if(got)return;if(j==o.size()){nodes();return;}auto[ty,t]=o[j];int n=ty==5?4:ty==4?3:fam[ty].size();for(int u=lo;u<n;u++){int r=ty==5?ff[t][u]:ty==4?arow[4][t][u]:fam[ty][u];selected.push_back(r);add(r,1);for(int e=0;e<21;e++)v[e]-=H[r][e];high(j+1,j+1<o.size()&&o[j+1]==o[j]?u:0);for(int e=0;e<21;e++)v[e]+=H[r][e];add(r,-1);selected.pop_back();if(got)return;}}
void run(){if(cnt[3]>7||cnt[5]>5||(!cnt[3]&&cnt[5]>3)){old++;FastOwner::DI::run();return;}init_();Tab::make();assert(selected.empty());fronts++;o.clear();for(int j=0;j<cnt[0];j++)o.push_back({0,0});for(int j=0;j<cnt[2];j++)o.push_back({2,0});for(auto zz:atom){assert(zz.first==4);o.push_back(zz);}for(int t:zz)o.push_back({5,t});for(int e=0;e<21;e++){v[e]=-14*z-2*cnt[3];for(int t=0;t<35;t++)if(cE[e][t])v[e]+=k+Rem[t];}high(0,0);}
}
