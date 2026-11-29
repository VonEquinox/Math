// Reconstruct all 21 cut multiplicities and the possible marked hole BEFORE selecting any of the D triangle supports.
namespace EarlyX{
using Z=std::array<int,7>;using H=std::array<int,21>;struct Rq{Z s{},d{};H c{},p{};unsigned mask=0;};Rq rv[462],ev;std::map<unsigned,std::vector<Rq>>yy;std::vector<int> fy,fe;bool cachedY=false,cachedE=false,cachedR=false,initialized=false;I35 oldR;Z rd{};H rc{};long long trials=0,genuineX=0,degreepass=0,capass=0;Z y{};H S{};
void inc(Rq&v,Rq const&q,int s){for(int i=0;i<7;i++){v.s[i]+=s*q.s[i];v.d[i]+=s*q.d[i];}for(int e=0;e<21;e++){v.c[e]+=s*q.c[e];v.p[e]+=s*q.p[e];}v.mask^=q.mask;}
void prep(std::vector<int>const&E){if(!initialized){initialized=true;for(int i=0;i<462;i++){auto &a=rv[i];a.s=rr[i].S;a.p=rr[i].P;a.d=Joint::Di[i];a.mask=BX::F[i];for(int e=0;e<21;e++)a.c[e]=Joint::F[i][e]+a.d[edgeP[e][0]]+a.d[edgeP[e][1]];}}
 if(!cachedY||zz!=fy){cachedY=true;fy=zz;yy.clear();Rq v;auto go=[&](auto&&self,int j,int lo)->void{if(j==zz.size()){yy[v.mask].push_back(v);return;}int t=zz[j];for(int l=lo;l<4;l++){int r=ff[t][l];inc(v,rv[r],1);self(self,j+1,j+1<zz.size()&&zz[j+1]==t?l:0);inc(v,rv[r],-1);}};go(go,0,0);}
 std::vector<int> m=E;m.insert(m.end(),exrows.begin(),exrows.end());if(!cachedE||m!=fe){cachedE=true;fe=m;ev={};for(int r:fe)inc(ev,rv[r],1);}
 if(!cachedR||oldR!=Rem){cachedR=true;oldR=Rem;rd={};rc={};for(int t=0;t<35;t++){for(int i:tc[t])rd[i]+=Rem[t];for(int e:te[t])rc[e]+=Rem[t];}}}
bool quota(H const&base,Z const&m,Z const&g,Z const&dp,int q){H lb{},ub{};Z srL{},srU{};int sumL=0,sumU=0;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1],b0=base[e]+y[i]+y[j]+(q==e?k-h:0),av=cnt[3]-g[i]-g[j]+S[e];assert(av>=0);
  lb[e]=std::max(S[e]+std::max(0,ui[i]-av)+std::max(0,ui[j]-av),b0-std::min(oi[i],oi[j])-(q==e?0:std::min(dp[i],dp[j])));
  ub[e]=std::min({m[i],m[j],rc[e],b0,S[e]+std::min(ui[i],g[j]-S[e])+std::min(ui[j],g[i]-S[e])});
  if(lb[e]>ub[e])return false;srL[i]+=lb[e];srL[j]+=lb[e];srU[i]+=ub[e];srU[j]+=ub[e];sumL+=lb[e];sumU+=ub[e];}
 if(sumL>3*cnt[3]||sumU<3*cnt[3])return false;for(int i=0;i<7;i++)if(srL[i]>2*m[i]||srU[i]<2*m[i])return false;capass++;return true;}
bool test(Z const&m,std::vector<int>const&E,unsigned mask){prep(E);Z g{};for(int i=0;i<7;i++)g[i]=m[i]-ui[i];S={};for(int j=0;j<cnt[3];j++)S[XG::edges[j]]++;auto it=yy.find(mask);assert(it!=yy.end());for(auto const&yv:it->second){trials++;Z d{};bool yes=true;for(int i=0;i<7;i++){int v=15*k-8*z+rd[i]-cnt[3]-4*g[i]-ev.d[i]-yv.d[i];if(v<0||v%2){yes=false;break;}d[i]=v/2;int o=d[i]-k+cnt[3]-m[i]+ev.s[i]+yv.s[i]+b;if(o!=oi[i]){yes=false;break;}}
 if(!yes)continue;H xc{},base{};Z dx{},m0{};for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1];int v=2*(d[i]+d[j])+2*z+ev.c[e]+yv.c[e]-rc[e]+g[i]+g[j]+3*S[e]-5*k;if(v<0||v%6){yes=false;break;}xc[e]=v/6;dx[i]+=xc[e];dx[j]+=xc[e];base[e]=ev.p[e]+yv.p[e]+g[i]+g[j]-S[e]+d[i]+d[j]-2*xc[e]-k;m0[i]+=base[e];m0[j]+=base[e];}if(!yes||dx!=d)continue;genuineX++;
 for(int q=0;q<21;q++){Z w0{},dp{},lo{},hi{};int mins=0,maxs=0;bool valid=true;for(int i=0;i<7;i++){w0[i]=m0[i]+b+((i==edgeP[q][0]||i==edgeP[q][1])?k-h:0)-2*m[i]-oi[i];
  lo[i]=std::max(0,w0[i]<0?(-w0[i]+4)/5:0);hi[i]=std::min(oi[i],w0[i]>P?-1:(P-w0[i])/5);if(lo[i]>hi[i]){valid=false;break;}mins+=lo[i];maxs+=hi[i];}
 if(!valid||mins>b||maxs<b)continue;auto walk=[&](auto&&self,int i,int n)->bool{if(i==7){if(n)return false;degreepass++;return quota(base,m,g,dp,q);}for(int u=lo[i];u<=std::min(hi[i],n);u++){y[i]=u;dp[i]=w0[i]+5*u;if(self(self,i+1,n-u))return true;}return false;};if(walk(walk,0,b))return true;}}
 return false;}
}
