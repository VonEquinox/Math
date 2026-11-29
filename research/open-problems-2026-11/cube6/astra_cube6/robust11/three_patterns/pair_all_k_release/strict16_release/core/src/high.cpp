#include "../include/unit_columns.hpp"
using I21=array<int,21>;using I7v=array<int,7>;using U32=uint32_t;int CM,CS,RR,LL,UU,HC,FEE,GMAX,FX[128],INC0[128],cfg_h;
void loadcfg(ifstream&f){f>>cfg_h>>CM>>CS>>RR>>LL>>UU>>HC>>FEE>>GMAX;assert(1<=GMAX&&GMAX<=240);for(int&x:FX)f>>x;for(int&x:INC0)f>>x;}
int h,B,C,a,b,c,e,dd,xc;vector<int>g240,fix,H,Z;vector<I7v>GG;W high;vector<int>pool[3];int n[3];long long full=0;int nrecord=0;ofstream body;int ids[7][7],triE[35][3],eroot[128],inc[7];
bool canonical(const vector<int>&v,vector<int>const&one,vector<int>&newg,bool column){newg.clear();for(int g:one){vector<int>x;for(int s:v)x.push_back(column?pc[g][s]:permutations7[g][s]);sort(x.begin(),x.end());if(x<v)return false;if(x==v)newg.push_back(g);}return true;}
extern vector<int>cent41,base0;

// Gamma is row(B\{j}) minus row({j}), summed j in B. A feasible system has
// sum gamma=T_01>=0. Only crossing-edge rows have gamma>0 (+3), and they all hit q.
// Hence cost=3*[hits q]-gamma is nonnegative on every row with total <=3h.
// There are at least two distinct crossing edges, so marked noncuts can spend at most h-2 hole hits.
int inh[462],fee[462],min41[7][2],min22[7][2];
void setguard(){for(int j=0;j<7;j++)for(int k=0;k<2;k++)min41[j][k]=min22[j][k]=999;
 for(int i=0;i<462;i++){auto b=cols[i];int aa=2-b[0]-b[1],g=0;for(int j=2;j<7;j++)g+=int(1-b[j]==1-aa)-int(b[j]==0);inh[i]=(aa==1);fee[i]=3*inh[i]-g;auto p=b;sort(p.begin(),p.end());bool cross=(p[6]==1&&inh[i]);assert(fee[i]>=0);assert(g<=0||cross&&g==3);if(p[6]==5)assert(fee[i]>=4);if(p[6]==4)assert(fee[i]>=3);}
 for(int j=0;j<7;j++){for(int k=0;k<7;k++)if(k!=j){int i=c41[j][k];min41[j][inh[i]]=min(min41[j][inh[i]],fee[i]);}for(int k=0;k<15;k++){int i=c221[j][k];min22[j][inh[i]]=min(min22[j][inh[i]],fee[i]);}}}
bool guard(bool complete){int n=0,f=0;for(int i:complete?H:base0)n+=inh[i],f+=fee[i];if(n>HC||f>FEE)return false;
 array<int,16>dp;dp.fill(999);dp[n]=f;auto add=[&](int* c){for(int x=HC;x>=0;x--)dp[x]=min(dp[x]+c[0],x?dp[x-1]+c[1]:999);};if(!complete)for(int j:cent41)add(min41[j]);for(int j:Z)add(min22[j]);return *min_element(dp.begin(),dp.end())<=FEE;}

void save(){if(!guard(true))return;vector<int>G;if(!canonical(Z,fix,G,false))return;W w=high;for(int j:Z)for(int t=0;t<64;t++)w[t]+=fw[c221[j][0]][t];I7v u{};int low=0,up=0,la=0;for(int j=0;j<7;j++){int z=w[wid[127^(1<<j)]]-FX[127^(1<<j)]+targetK+dd-2*dd*(j<2)-B+C;if(z%2)return;u[j]=z/2;int l=max(0,-u[j]),r=min(B,C-u[j]);if(l>r)return;low+=l;up+=r;if(j<2)la+=l;}if(low>2*B||up<2*B||la>B)return;
int D=0;for(int i=0;i<21;i++){int m=edge[i],v=w[wid[m]]-FX[m]+targetK+dd*(1-2*(pop(m&3)%2))-B-C;for(int j=0;j<7;j++)if(m>>j&1)v+=2*u[j];if(v%4)return;if((v/4)&1)D|=1<<i;}for(int z:inc)if(pop(z&D)%2)return;for(int i=0;i<35;i++){int m=tr[i],q=127^m,v=FX[q]-targetK-dd*(1-2*(pop(q&3)%2))+B-C;for(int j=0;j<7;j++)if(m>>j&1)v+=2*u[j];for(int e:triE[i])v+=4*((D>>e)&1);if((w[wid[q]]-v)%8)return;}
assert(GMAX%G.size()==0);full+=GMAX/G.size();ostringstream s;for(int k:H)for(int j:cols[k])s<<j<<' ';for(int j:Z)s<<j<<' ';for(int z:u)s<<z<<' ';s<<D<<' '<<G.size()<<' '<<GMAX/G.size()<<'\n';for(int g:G){for(int j:permutations7[g])s<<j<<' ';s<<'\n';}body<<s.str();nrecord++;}
vector<int>cent41,base0,Gi0,Gi1,Gi2;W wcore;
bool margin(){if(!guard(false))return false;W w=wcore;for(int j:cent41)for(int k=0;k<7;k++)w[wid[127^(1<<k)]]-=10*(j==k);for(int j:Z)w[wid[127^(1<<j)]]-=20;int lo=0,hi=0,la=0;for(int i=0;i<7;i++){int t=w[wid[127^(1<<i)]]-FX[127^(1<<i)]+targetK+dd-2*dd*(i<2)-B+C;if(t%2)return false;int x=t/2,l=max(0,-x),u=min(B,C-x);if(l>u)return false;lo+=l;hi+=u;if(i<2)la+=l;}return lo<=2*B&&hi>=2*B&&la<=B;}
void ors(int i,int prev,vector<int>&o){if(i==b){auto v=o;sort(v.begin(),v.end());if(!canonical(v,Gi2,fix,true))return;H=base0;H.insert(H.end(),o.begin(),o.end());high=wcore;for(int id:o)for(int k=0;k<64;k++)high[k]+=fw[id][k];save();H=base0;return;}int j=cent41[i];for(int k=(i&&cent41[i-1]==j?prev:0);k<7;k++)if(k!=j){o.push_back(c41[j][k]);ors(i+1,k,o);o.pop_back();}}
void z22(int i,int left){if(!left){if(!canonical(Z,Gi1,Gi2,false)||!margin())return;vector<int>o;ors(0,0,o);return;}for(int j=i;j<7;j++){Z.push_back(j);z22(j,left-1);Z.pop_back();}}
void z41(int i,int left){if(!left){if(!canonical(cent41,Gi0,Gi1,false))return;z22(0,e);return;}for(int j=i;j<7;j++){cent41.push_back(j);z41(j,left-1);cent41.pop_back();}}
void go(int i,int first,int left){if(i==3){auto sorted=H;sort(sorted.begin(),sorted.end());if(!canonical(sorted,g240,Gi0,true))return;base0=H;wcore={};for(int j:H)for(int k=0;k<64;k++)wcore[k]+=fw[j][k];z41(0,b);return;}if(!left){go(i+1,0,i<2?n[i+1]:0);return;}for(int j=first;j<(int)pool[i].size();j++){if(cfg_h==0 && CS<=1 && (inh[pool[i][j]] || fee[pool[i][j]])) continue; H.push_back(pool[i][j]);go(i,j,left-1);H.pop_back();}}
int main(int ac,char**av){assert(ac==2);targetK=atoi(getenv("TARGET_K"));assert(targetK>0);init();setguard();map<G,int>pi;for(int j=0;j<5040;j++)pi[permutations7[j]]=j;for(int i=0;i<21;i++)for(int j=0;j<7;j++)if(edge[i]>>j&1)inc[j]|=1<<i;for(int i=0;i<35;i++){int z=0;for(int j=0;j<21;j++)if((tr[i]&edge[j])==edge[j])triE[i][z++]=j;assert(z==3);}
for(int j=0;j<462;j++){auto t=cols[j];sort(t.begin(),t.end());if(t[6]==5)pool[0].push_back(j);if(t[6]==4)pool[1].push_back(j);if(t[6]==3&&t[5]==2)pool[2].push_back(j);}
ifstream jobs(av[1]);string cfgname,out;while(jobs>>cfgname>>a>>b>>c>>e>>B>>out){ifstream config(cfgname);loadcfg(config);h=cfg_h;dd=targetK-h;C=RR-2*B;g240.clear();for(int k=0;k<GMAX;k++){G g;for(int&j:g)config>>j;int v=pi.at(g);assert(pm[v][3]==3);g240.push_back(v);}assert(config);n[0]=a;n[1]=0;n[2]=c;full=0;nrecord=0;fix.clear();H.clear();Z.clear();cent41.clear();base0.clear();string t=out+".part";body.open(t);if(4*a+3*b<=FEE)go(0,0,a);body.close();ofstream o(out);o<<h<<' '<<a+b+c<<' '<<e<<' '<<B<<' '<<C<<' '<<full<<' '<<nrecord<<'\n';{ifstream src(t);o<<src.rdbuf();}o.close();remove(t.c_str());cout<<"HIGH "<<out<<" rows "<<nrecord<<" labelled "<<full<<endl;}return 0;}
