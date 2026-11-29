/* Independent specialized square-root check. Directly computes all characters of 156 native affine rows, and solves a five-part constraint graph derived from the twenty ABB four-characters. */
#include <bits/stdc++.h>
using namespace std; using I=array<int,35>; using H=array<int,7>; using W=array<int,64>;int pc(int v){return __builtin_popcount(v);}int sg(int x,int y){return 1-2*(pc(x&y)&1);}
struct Normal{H b;I F;H U;};vector<Normal> catalogue;vector<int>T;int by32[5][2];vector<int> by221[5],by311,by2111;H y6;I y4,base;int k0,rem[5],n22[5],n32[5][2];long long corners,cmpl,ABB,BBB,M6,surv;vector<int> slots[5][5];vector<I>choices[5];I walk;H cover;const int ALL=31;
void end4(){ABB++;I d{};for(int t=0;t<35;t++){int r=walk[t]-y4[t];if(r<0||r%8)return;d[t]=r/8;if(pc(T[t]&3)==0&&r%24)return;if(pc(T[t]&3)==1&&r)return;}BBB++;
 int idx[5];for(int t=0;t<35;t++)if((T[t]&3)==3)idx[__builtin_ctz(T[t]&~3)-2]=t;
 int ub=200;for(int j=0;j<5;j++)ub=min(ub,d[idx[j]]);for(int m=0;m<=ub;m++){int low=0,up=0;bool ok=true;for(int j=0;j<5;j++){int v=d[idx[j]]-m,u=v%3;if(v<0){ok=false;break;}low+=u;up+=v;}if(ok&&m>=low&&m<=up&&(m-low)%3==0){cmpl++;return;}}}
void dfs(int alive){if(!alive){end4();return;}int i0=-1;vector<int>best;
 for(int i=0;i<5;i++)if((alive>>i)&1){vector<int>L;for(int a=0;a<choices[i].size();a++){
   bool ok=true;for(int j=0;j<5&&ok;j++)if(i!=j&&!(alive>>j&1))for(int t:slots[i][j])if(walk[t]+choices[i][a][t]!=y4[t]){ok=false;break;}
   if(ok)L.push_back(a);
 }if(L.empty())return;if(i0<0||L.size()<best.size()){i0=i;best.swap(L);}}
 for(int a:best){corners++;for(int t=0;t<35;t++)walk[t]+=choices[i0][a][t];dfs(alive^(1<<i0));for(int t=0;t<35;t++)walk[t]-=choices[i0][a][t];}}
void fills(int i,int at,int n,I &a){if(!n){int mask=3|(1<<(i+2));int t=find(T.begin(),T.end(),mask)-T.begin();int d=base[t]+a[t]-y4[t];if(d>=0&&d%8==0)choices[i].push_back(a);return;}for(int j=at;j<by221[i].size();j++){auto&c=catalogue[by221[i][j]].F;for(int t=0;t<35;t++)a[t]+=c[t];fills(i,j,n-1,a);for(int t=0;t<35;t++)a[t]-=c[t];}}
void select(int j,int m0,int m1){if(j<5){for(int a=0;a<=m0;a++)for(int b=0;b<=m1;b++){int l=rem[j]-a-b;if(l<0||l%2)continue;n22[j]=l/2;n32[j][0]=a;n32[j][1]=b;select(j+1,m0-a,m1-b);}return;}
 if(m0||m1)return;M6++;base={};H u{};for(int i=0;i<5;i++){for(int z=0;z<2;z++){auto& s=catalogue[by32[i][z]];for(int t=0;t<35;t++)base[t]+=n32[i][z]*s.F[t];for(int t=0;t<7;t++)u[t]+=n32[i][z]*s.U[t];}for(int t=0;t<7;t++)u[t]+=n22[i]*catalogue[by221[i][0]].U[t];}assert(u==y6);
 for(int i=0;i<5;i++){choices[i].clear();I a{};fills(i,0,n22[i],a);if(choices[i].empty())return;}walk=base;dfs(ALL);}
void decomp(H b,int p,int rem0){if(p<6){for(int u=0;u<=rem0;u++){b[p]=u;decomp(b,p+1,rem0-u);}return;}b[6]=rem0;H c;for(int i=0;i<7;i++)c[i]=1-b[i];if(!((c[0]+c[1]==0&&min(c[0],c[1])>=-1)||(c[0]+c[1]==2&&*min_element(c.begin()+2,c.end())>=-1)))return;
 Normal f{b};for(int x=1;x<64;x++){int v=0;for(int i=0;i<6;i++)if(x>>i&1)v+=c[i];if(v!=1)continue;for(int z=0;z<35;z++)f.F[z]+=sg(x,127^T[z]);for(int z=0;z<7;z++)f.U[z]+=sg(x,127^(1<<z));}
 int id=catalogue.size();catalogue.push_back(f);H so=b;sort(so.begin(),so.end());int cent;
 if(so[6]==3&&so[5]==2){int i=find(b.begin(),b.end(),3)-b.begin(),j=find(b.begin(),b.end(),2)-b.begin();assert(i>=2&&j<2);by32[i-2][j]=id;for(int s=0;s<7;s++)assert(f.U[s]==(s==i?-15:s==j?5:-5));}
 else if(so[6]==2&&so[5]==2){cent=find(b.begin(),b.end(),1)-b.begin();assert(cent>=2);by221[cent-2].push_back(id);for(int t=0;t<7;t++)assert(f.U[t]==(t==cent?-20:0));for(int t=0;t<35;t++)if(!(T[t]>>cent&1))assert(f.F[t]==0);}
 else{for(int u:f.U)assert(u==0);if(so[6]==3){cent=find(b.begin(),b.end(),3)-b.begin();assert(cent>=2);by311.push_back(id);for(int t=0;t<35;t++)assert(f.F[t]==((T[t]&3)==3?(-8-8*!!(T[t]>>cent&1)):0));}
 else if(so[6]==2){by2111.push_back(id);for(int t=0;t<35;t++)assert((f.F[t]==0||f.F[t]==-24)&&(!(pc(T[t]&3)==1)||f.F[t]==0));}
 else for(int u:f.F)assert(u==0);}}
int main(int ac,char **av){for(int t=0;t<128;t++)if(pc(t)==3)T.push_back(t);
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(i!=j)for(int t=0;t<35;t++)if(pc(T[t]&3)==1&&((T[t]>>(i+2))&1)&&((T[t]>>(j+2))&1))slots[i][j].push_back(t);
 for(auto &row:by32)row[0]=row[1]=-1;decomp({},0,5);assert(catalogue.size()==156&&by311.size()==5&&by2111.size()==60);for(int i=0;i<5;i++)assert(by32[i][0]>=0&&by32[i][1]>=0&&by221[i].size()==14);k0=atoi(av[2]);ifstream f(av[1]);string ln;int ix=0;while(getline(f,ln)){stringstream s(ln);int v;W y{};y.fill(k0);y[0]=y[3]=0;if(ac>3){for(int& a:y){s>>a;assert(s);}assert(y[0]==0&&y[3]==0);}else while(s>>v)y[v]++;y4={};y6={};for(int v=0;v<64;v++){for(int t=0;t<35;t++)y4[t]+=y[v]*sg(v,127^T[t]);for(int i=0;i<7;i++)y6[i]+=y[v]*sg(v,127^(1<<i));}corners=cmpl=ABB=BBB=M6=0;
 for(int c=0;c<=63;c++){int a=y6[0]+5*c,b=y6[1]+5*c;if(a<0||b<0||a%10||b%10||(a+b)/10!=c)continue;bool ok=true;for(int j=0;j<5;j++){int v=-5*c-y6[j+2];if(v<0||v%10)ok=false;else rem[j]=v/10;}if(ok)select(0,a/10,b/10);}
 cout<<"mark "<<ix++<<" six-partitions "<<M6<<" graph nodes "<<corners<<" ABB "<<ABB<<" BBB "<<BBB<<" fourth-passes "<<cmpl<<endl;surv+=cmpl;}
 cout<<"TOTAL "<<k0<<" patterns "<<ix<<" four-moment survivors "<<surv<<endl;return 0;}
