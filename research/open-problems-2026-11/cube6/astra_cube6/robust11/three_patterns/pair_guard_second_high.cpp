#define main generic_old_upper
#include "../../upper_independent.cpp"
#undef main
using I21=array<int,21>;using I7v=array<int,7>;using U32=uint32_t;int h,B,C,a,b,c,e,dd,xc;vector<int>g240,fix,H,Z;vector<I7v>GG;W high;vector<int>pool[3];int n[3];long long full=0;vector<string>records;int ids[7][7],triE[35][3],eroot[128],inc[7];
bool canonical(const vector<int>&v,vector<int>const&one,vector<int>&newg,bool column){newg.clear();for(int g:one){vector<int>x;for(int s:v)x.push_back(column?pc[g][s]:permutations7[g][s]);sort(x.begin(),x.end());if(x<v)return false;if(x==v)newg.push_back(g);}return true;}

int qhit[462],jump[462];vector<pair<int,int>> opt[7];
void nativeguard(){for(int j=0;j<462;j++){auto b=cols[j];auto hit=[&](int s){int v=0;for(int k=0;k<7;k++)if(s>>k&1)v+=1-b[k];return int(v==1);};qhit[j]=hit(3);for(int i=2;i<7;i++)jump[j]+=hit(3|(1<<i))-hit(1<<i);}
 for(int j=0;j<7;j++){set<pair<int,int>>t;for(int i:c221[j])t.insert({qhit[i],jump[i]});opt[j].assign(t.begin(),t.end());}}
bool guard(){int hits=0,delta=0;for(int id:H)hits+=qhit[id],delta+=jump[id];auto rec=[&](auto&&self,int i,int h0,int d)->bool{if(h0+2>h||d+3*(h-h0)<0)return false;if(i==(int)Z.size())return true;for(auto [t,g]:opt[Z[i]])if(self(self,i+1,h0+t,d+g))return true;return false;};return rec(rec,0,hits,delta);}

void save(){if(!guard())return;vector<int>G;if(!canonical(Z,fix,G,false))return;W w=high;for(int j:Z)for(int t=0;t<64;t++)w[t]+=fw[c221[j][0]][t];I7v u{};int low=0,up=0,la=0;for(int j=0;j<7;j++){int z=w[wid[127^(1<<j)]]+11+dd-2*dd*(j<2)-B+C;if(z%2)return;u[j]=z/2;int l=max(0,-u[j]),r=min(B,C-u[j]);if(l>r)return;low+=l;up+=r;if(j<2)la+=l;}if(low>2*B||up<2*B||la>B)return;
int D=0;for(int i=0;i<21;i++){int m=edge[i],v=w[wid[m]]+11+dd*(1-2*(pop(m&3)%2))-B-C;for(int j=0;j<7;j++)if(m>>j&1)v+=2*u[j];if(v%4)return;if((v/4)&1)D|=1<<i;}for(int z:inc)if(pop(z&D)%2)return;for(int i=0;i<35;i++){int m=tr[i],q=127^m,v=-11-dd*(1-2*(pop(q&3)%2))+B-C;for(int j=0;j<7;j++)if(m>>j&1)v+=2*u[j];for(int e:triE[i])v+=4*((D>>e)&1);if((w[wid[q]]-v)%8)return;}
assert(240%G.size()==0);full+=240/G.size();ostringstream s;for(int k:H)for(int j:cols[k])s<<j<<' ';for(int j:Z)s<<j<<' ';for(int z:u)s<<z<<' ';s<<D<<' '<<G.size()<<' '<<240/G.size()<<'\n';for(int g:G){for(int j:permutations7[g])s<<j<<' ';s<<'\n';}records.push_back(s.str());}
void zo(int i,int left){if(!left){save();return;}for(int j=i;j<7;j++){Z.push_back(j);zo(j,left-1);Z.pop_back();}}
void go(int i,int first,int left){if(!guard())return;if(i==3){vector<int>sorted=H;sort(sorted.begin(),sorted.end());if(!canonical(sorted,g240,fix,true))return;high={};for(int j:H)for(int t=0;t<64;t++)high[t]+=fw[j][t];zo(0,e);return;}
if(!left){go(i+1,0,i<2?n[i+1]:0);return;}for(int j=first;j<(int)pool[i].size();j++){H.push_back(pool[i][j]);go(i,j,left-1);H.pop_back();}}
int main(int ac,char**av){assert(ac==8);h=atoi(av[1]);a=atoi(av[2]);b=atoi(av[3]);c=atoi(av[4]);e=atoi(av[5]);B=atoi(av[6]);C=25-2*h-2*B;dd=11-h;targetK=11;init();nativeguard();for(int i=0;i<5040;i++)if(pm[i][3]==3)g240.push_back(i);assert(g240.size()==240);for(int i=0;i<21;i++)for(int j=0;j<7;j++)if(edge[i]>>j&1)inc[j]|=1<<i;for(int i=0;i<35;i++){int z=0;for(int j=0;j<21;j++)if((tr[i]&edge[j])==edge[j])triE[i][z++]=j;assert(z==3);}
for(int j=0;j<462;j++){auto t=cols[j];sort(t.begin(),t.end());if(t[6]==5)pool[0].push_back(j);if(t[6]==4)pool[1].push_back(j);if(t[6]==3&&t[5]==2)pool[2].push_back(j);}n[0]=a;n[1]=b;n[2]=c;go(0,0,a);ofstream o(av[7]);o<<h<<' '<<a+b+c<<' '<<e<<' '<<B<<' '<<C<<' '<<full<<' '<<records.size()<<'\n';for(auto&s:records)o<<s;cout<<"h "<<h<<" shape "<<a<<' '<<b<<' '<<c<<' '<<e<<" pair "<<B<<" triangle "<<C<<" degree-admissible labelled high frames "<<full<<" orbits "<<records.size()<<endl;return 0;}
