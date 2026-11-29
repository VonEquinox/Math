// Distinct proof order. Mark the high 32 terms and the 221 zero labels first. A triangle codegree boundary, including the pointwise degree and parity, forces the 15 odd root triples after other triples are selected. No invariant system assumed.
#include <bits/stdc++.h>
#define main previous_upper_main
#include "../../upper_independent.cpp"
#undef main
namespace L {
#define main previous_terminal_main
#include "../../lower_exact.cpp"
#undef main
}
using u32=uint32_t;using u64=uint64_t;using BSeven=array<int,7>;using I21=array<int,21>;using I35=array<int,35>;
int Hh,C32,N22,Bn,Cn,gi;int ep[7][7],te[35][3],ri[128],cm[128],rootT[7][21],incE[7];
I21 P,co2;I35 Tm;BSeven pd,td,bb,xx;vector<I21>trans;u32 DE;set<int>marked;vector<int>hi,zeros;W wh;
vector<int>opts[7][5];long long pvis=0,pcan=0,pre=0,compv=0,ttotal=0,cand3=0,whole=0,lower=0,ns=0;
struct NR{array<unsigned char,7>de{},ts{};u32 boundary=0;};using NRV=array<vector<NR>,128>;map<pair<int,int>,NRV> nrpre;
NRV const& getnr(int r,int s){auto key=make_pair(r,s);if(nrpre.count(key))return nrpre.at(key);assert(s<=7);auto&tb=nrpre[key];NR v;int count=0;auto rec=[&](auto&&self,int j,int n,int par)->void{if(!n){tb[par].push_back(v);count++;return;}for(int a=j;a<35;a++){int t=tr[a];if(t>>r&1)continue;int pos=s-n;v.ts[pos]=a;for(int e:te[a])v.boundary^=1u<<e;for(int j=0;j<7;j++)v.de[j]+=t>>j&1;self(self,a,n-1,par^t);for(int j=0;j<7;j++)v.de[j]-=t>>j&1;for(int e:te[a])v.boundary^=1u<<e;}};rec(rec,0,s,0);int C=1;for(int i=1;i<=s;i++)C=C*(19+i)/i;assert(count==C);return tb;}
using MM=unordered_multimap<u64,int>;map<vector<int>,MM> tables;MM*T3=nullptr;
u64 key3(const I35&a){u64 v=0;for(int x:a){x%=3;if(x<0)x+=3;v=3*v+x;}return v;}
MM& M3(vector<int>const&zs){if(tables.count(zs))return tables.at(zs);MM&m=tables[zs];I35 w{};auto f=[&](auto&&self,int j,int last,int code)->void{if(j==(int)zs.size()){m.emplace(key3(w),code);return;}int x=zs[j];for(int i=(j&&zs[j-1]==x?last:0);i<15;i++){int c=c221[x][i];for(int t=0;t<35;t++)w[t]+=fw[c][wid[127^tr[t]]];self(self,j+1,i,15*code+i);for(int t=0;t<35;t++)w[t]-=fw[c][wid[127^tr[t]]];}};f(f,0,0,0);return m;}
I21 y2base;I35 y4base;int sg(int a,int b){return 1-2*(pop(a&b)&1);}
bool planted=false;I35 plantedT;int seenPlant=0;
void terminal(){ttotal++;if(planted){seenPlant+=(Tm==plantedT);return;}I35 y4,need;I21 y2;co2={};for(int t=0;t<35;t++)if(Tm[t])for(int e:te[t])co2[e]+=Tm[t];for(int t=0;t<35;t++){int v=y4base[t]+8*Tm[t];for(int e:te[t])v+=4*(P[e]-co2[e]);y4[t]=v;need[t]=v-wh[wid[127^tr[t]]];}auto[z,end]=T3->equal_range(key3(need));if(z==end)return;
for(int k=0;k<21;k++){int a=__builtin_ctz((unsigned)edge[k]),b=__builtin_ctz((unsigned)(edge[k]^(1<<a)));y2[k]=y2base[k]-4*(pd[a]+pd[b])+4*(P[k]+co2[k]);}
for(;z!=end;++z){cand3++;vector<int>H=hi;int code=z->second;for(int j=(int)zeros.size()-1;j>=0;j--){H.push_back(c221[zeros[j]][code%15]);code/=15;}assert(!code);L::A35 Z;L::A21 D;bool ok=true;for(int t=0;t<35;t++){int l=-y4[t];for(int c:H)l+=fw[c][wid[127^tr[t]]];assert(l%24==0);if(l<0){ok=false;break;}Z[t]=l/24;}if(!ok)continue;
for(int k=0;k<21;k++){int d=-y2[k];for(int c:H)d+=fw[c][wid[edge[k]]];assert(d%8==0);D[k]=d/8;}whole++;L::Search s;bool res=s.orient(Z,D);lower+=s.orientnodes;if(!res)continue;for(int t=0;t<35;t++)for(int j=0;j<4;j++){int z=s.ZZ[t][j];if(!z)continue;Bv b{};for(int i=0;i<7;i++)b[i]=(tr[t]>>i)&1;b[L::zmembers[t][j]]=2;H.insert(H.end(),z,mk(b));}
for(int k=0;k<21;k++)if(s.EE[k]){Bv b{};for(int j=0;j<7;j++)b[j]=1-(edge[k]>>j&1);H.insert(H.end(),s.EE[k],mk(b));}assert(H.size()==27);int native[128]{};for(int x:split){for(int c:H){int t=0;for(int j=0;j<7;j++)if(x>>j&1)t+=cols[c][j];native[x]+=t==pop(x)-1;}assert(x==3?native[x]==Hh:native[x]>=11);}cout<<"TRUE h "<<Hh<<" raw original ids";for(int c:H)cout<<' '<<c;cout<<endl;exit(7);}}
void roots(int r,int m,NR const&v,u32 A){pre++;u32 base=(A^v.boundary)&~u32(incE[r]);BSeven d{};int tot=0;
for(int j=0;j<7;j++)if(j!=r){int x=td[j]-v.de[j]-__builtin_popcount(base&incE[j]);if(x<0||x%2)return;d[j]=x/2;tot+=d[j];}if(tot%2)return;int edges=tot/2;if(2*edges+__builtin_popcount(base)!=td[r])return;compv++;Tm={};for(int i=0;i<m;i++)Tm[v.ts[i]]++;for(u32 v=base;v;v&=v-1)Tm[rootT[r][__builtin_ctz(v)]]++;
auto f=[&](auto&&self,int j,int rem)->void{if(!rem){terminal();return;}if(*max_element(d.begin(),d.end())>rem)return;for(int k=j;k<21;k++)if(!(edge[k]>>r&1)){int a=__builtin_ctz((unsigned)edge[k]),b=__builtin_ctz((unsigned)(edge[k]^(1<<a)));if(!d[a]||!d[b])continue;d[a]--;d[b]--;Tm[rootT[r][k]]+=2;self(self,k,rem-1);Tm[rootT[r][k]]-=2;d[a]++;d[b]++;}};f(f,0,edges);}
void endpair(u32 Pmask){pvis++;int odd=0,r=0;for(int i=0;i<7;i++){td[i]=pd[i]+bb[i];if(td[i]<0||td[i]>Cn)return;if(td[i]>td[r])r=i;if(pd[i]%2)odd^=1<<i;}assert(accumulate(td.begin(),td.end(),0)==3*Cn);for(auto&g:trans){for(int k=0;k<21;k++){int a=P[g[k]];if(a<P[k])return;if(a>P[k])break;}}pcan++;
u32 A=DE^Pmask^cm[odd];for(int i=0;i<7;i++)assert(!(__builtin_popcount(A&incE[i])&1));
int m=Cn-td[r],par=0;for(int j=0;j<7;j++)if(j!=r&&((td[j]&1)^((A>>ep[r][j])&1)))par^=1<<j;for(auto&v:getnr(r,m)[par])roots(r,m,v,A);}
void pairgen(int j,int n,u32 parity){if(!n){endpair(parity);return;}for(int k=j;k<21;k++)if(edge[k]!=3){int x=edge[k],a=__builtin_ctz((unsigned)x),b=__builtin_ctz((unsigned)(x^(1<<a)));if(pd[a]+bb[a]>=Cn||pd[b]+bb[b]>=Cn)continue;P[k]++;pd[a]++;pd[b]++;pairgen(k,n-1,parity^(1u<<k));P[k]--;pd[a]--;pd[b]--;}}
#ifndef BOUNDARY_CONTROL
int main(int ac,char**av){assert(ac==2||ac==4);ifstream f(av[1]);int nl,nc,first=ac==4?atoi(av[2]):0,last=ac==4?atoi(av[3]):100000;f>>Hh>>C32>>N22>>Bn>>Cn>>nl>>nc;targetK=11;init();L::init();for(int t=0;t<35;t++){ri[tr[t]]=t;int x=0;for(int e=0;e<21;e++)if((tr[t]&edge[e])==edge[e])te[t][x++]=e;assert(x==3);}for(int k=0;k<21;k++){int a=__builtin_ctz((unsigned)edge[k]),b=__builtin_ctz((unsigned)(edge[k]^(1<<a)));ep[a][b]=ep[b][a]=k;incE[a]|=1<<k;incE[b]|=1<<k;for(int j=0;j<7;j++)if(!(edge[k]>>j&1))rootT[j][k]=ri[edge[k]|(1<<j)];}for(int t=0;t<128;t++)for(int k=0;k<21;k++)if(pop(t&edge[k])==1)cm[t]|=1<<k;
int sum=0;for(gi=0;gi<nc;gi++){hi.clear();zeros.resize(N22);for(int j=0;j<C32;j++){Bv b{};for(int&x:b)f>>x;hi.push_back(mk(b));}for(int&j:zeros)f>>j;for(int&x:bb)f>>x;f>>DE;int G,o;f>>G>>o;sum+=o;assert(G*o==240);trans.clear();for(int j=0;j<G;j++){BSeven g{};for(int&x:g)f>>x;I21 E;for(int i=0;i<21;i++){int z=0;for(int j=0;j<7;j++)if(edge[i]>>j&1)z|=1<<g[j];E[i]=er[z];}trans.push_back(E);}if(gi<first||gi>=last)continue;
wh={};for(int i:hi)for(int k=0;k<64;k++)wh[k]+=fw[i][k];T3=&M3(zeros);int d=11-Hh;for(int t=0;t<35;t++){int u=0;for(int j=0;j<7;j++)if(tr[t]>>j&1)u+=bb[j];y4base[t]=-11-d*sg(127^tr[t],3)+Bn-Cn+2*u;}for(int k=0;k<21;k++){int u=0;for(int j=0;j<7;j++)if(edge[k]>>j&1)u+=bb[j];y2base[k]=-11-d*sg(edge[k],3)+Bn+Cn-2*u;}
auto before=ttotal;auto p0=pcan,h0=whole;pairgen(0,Bn,0);cout<<"case "<<gi<<" high orbit "<<o<<" pair reps "<<pcan-p0<<" boundary-constrained target multisets "<<ttotal-before<<" nonnegative full fourth "<<whole-h0<<endl;}
assert(sum==nl);cout<<"COMPLETE h "<<Hh<<" high32 "<<C32<<" high221 "<<N22<<" selected high range "<<first<<' '<<min(last,nc)<<" pairs "<<pvis<<" orbit reps "<<pcan<<" nonroot graphs "<<pre<<" root-eligible "<<compv<<" integral triangle targets "<<ttotal<<" ternary high matches "<<cand3<<" full fourth "<<whole<<" exact orientation nodes "<<lower<<" native systems zero"<<endl;return 0;}

#endif
