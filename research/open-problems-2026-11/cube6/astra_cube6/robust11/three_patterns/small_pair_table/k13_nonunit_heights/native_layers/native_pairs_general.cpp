// Use only when the uniform singleton target holds and all ordinary pairs have at most one surplus unit in TOTAL.
// This decoder neither hypothesizes T nor specifies any cut/41 orientations beforehand.
#include "paircore_general.hpp"
using U16=uint16_t;using S8=int8_t;using Tiny=array<S8,7>;using TinyE=array<S8,21>;
U16 sw[21];int gr21(I21 const&a){int x=0;for(int i=0;i<21;i++)if(a[i]&1)x^=sw[i];return x;}
struct U41{Tiny deg;TinyE edge;};vector<U41>groups[1<<15];
struct Token{int ty,canon;vector<int> rows;Tiny ones[2];TinyE pairs;U16 sy;};vector<Token>tokens;vector<int>typ[7],tkid,ordTok;vector<vector<unsigned short>>tg;
struct Hi{Tiny L{};vector<int> ids;};map<int,vector<vector<int>>> highmap;int places=0;vector<int> fixedRows,ys,jchoice;I7 baseS,ps,missV;I21 Bp;U16 targetKey=0;int maxLC=0,totalLC=0,addedHI=0;L frames0=0,og0=0,signs0=0,ydone=0,xgood=0,tgood=0;bool fixed_q=false;int fixed_mark=-1;
int codeL(I7 const&v){int u=0;for(auto j:v)u=5*u+j;return u;}
void setup_tokens(){
 int cc=0;for(int e=0;e<21;e++)if(edgeP[e][0])sw[e]=1<<cc++;assert(cc==15);for(int e=0;e<21;e++)if(!edgeP[e][0]){int i=edgeP[e][1];for(int j=1;j<7;j++)if(j!=i)sw[e]^=sw[ep[i][j]];}
 tkid.assign(462,-1);map<pair<int,I21>,int>mm;
 for(int t:{3,4,5})for(int j:fam[t]){auto&r=rr[j];auto v=make_pair(t,r.P);int id;if(!mm.count(v)){id=tokens.size();mm[v]=id;Token Q{};Q.ty=t;Q.canon=j;copy(r.P.begin(),r.P.end(),Q.pairs.begin());Q.sy=gr21(r.P);tokens.push_back(Q);typ[t].push_back(id);}else id=mm[v];tkid[j]=id;auto&x=tokens[id];assert(x.rows.size()<2);copy(r.S.begin(),r.S.end(),x.ones[x.rows.size()].begin());x.rows.push_back(j);}
 for(auto&x:tokens)assert(x.rows.size()==(x.ty==5?2:1));assert(typ[3].size()==105&&typ[4].size()==105&&typ[5].size()==70);
 for(int g=0;g<5040;g++){vector<unsigned short>m;for(auto&t:tokens)m.push_back(tkid[act[g][t.canon]]);tg.push_back(m);}}
void buildO(){for(auto&v:groups)v.clear();U41 o{};auto f=[&](auto&&self,int i,int left,U16 rep)->void{if(!left){groups[rep].push_back(o);return;}for(int j=i;j<21;j++){o.edge[j]++;o.deg[edgeP[j][0]]++;o.deg[edgeP[j][1]]++;self(self,j,left-1,rep^sw[j]);o.edge[j]--;o.deg[edgeP[j][0]]--;o.deg[edgeP[j][1]]--;}};f(f,0,b,0);long long x=0;for(auto&v:groups)x+=v.size();long long C=1;for(int i=1;i<=b;i++)C=C*(20+i)/i;assert(x==C);}
void buildHi(){highmap.clear();vector<int>order,chosen;for(int t:{0,2})for(int i=0;i<cnt[t];i++)order.push_back(t);I7 L{};maxLC=cnt[0]+cnt[2];totalLC=cnt[0]+2*cnt[2];assert(maxLC<5);auto f=[&](auto&&self,int k)->void{if(k==order.size()){highmap[codeL(L)].push_back(chosen);return;}int t=order[k],lo=k&&order[k-1]==t?chosen.back():-1;for(int j:fam[t])if(j>=lo){for(int i=0;i<7;i++)L[i]+=1-rr[j].S[i];chosen.push_back(j);self(self,k+1);chosen.pop_back();for(int i=0;i<7;i++)L[i]-=1-rr[j].S[i];}};f(f,0);}
struct PS{TinyE x{};Tiny deg{};U16 syn=0;uint32_t nz=0;};vector<PS>PX;PS const*cur;
void buildP(){PX.clear();PS t;auto f=[&](auto&&self,int l,int rest)->void{if(!rest){PX.push_back(t);return;}for(int v=l;v<21;v++){auto i=edgeP[v][0],j=edgeP[v][1];if(!t.x[v])t.nz|=1u<<v;t.x[v]++;t.deg[i]++;t.deg[j]++;t.syn^=sw[v];self(self,v,rest-1);t.syn^=sw[v];t.deg[i]--;t.deg[j]--;if(!--t.x[v])t.nz^=1u<<v;}};f(f,0,P);long long C=1;for(int i=1;i<=P;i++)C=C*(20+i)/i;assert(PX.size()==C);}
struct Gate{int a,flag,yy;};array<vector<Gate>,7>possible;
bool actual(U41 const&o,int em,int qm){
 int i0=__builtin_ctz((unsigned)qm),i1=__builtin_ctz((unsigned)(qm&(qm-1)));int q=ep[i0][i1];if(cur->x[q]|| (mode && bool(qm&1)!=(mode==1)))return false;if(fixed_q&&q!=fixed_mark)return false;auto it=highmap.find(codeL(missV));if(it==highmap.end())return false;ydone++;
 for(int i=0;i<7;i++){d[i]=sig[i]-(baseS[i]+maxLC-missV[i])-b+o.deg[i];if(d[i]<0||d[i]>z||y[i]<0||y[i]>o.deg[i])return false;}
 if(accumulate(d.begin(),d.end(),0)!=2*z)return false;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1],w=Bp[e]+d[i]+d[j]+y[i]+y[j]-o.edge[e]-k+(e==q?k-h:0)-cur->x[e];if(w<0||w%2)return false;X[e]=w/2;}
 for(int i=0;i<7;i++){int s=0;for(int j=0;j<7;j++)if(j!=i)s+=X[ep[i][j]];if(s!=d[i])return false;}xgood++;
 // Construct all true physical tokens AFTER singleton mod5, h, pair parities, and cut graph pass.
 selected=fixedRows;for(int v:jchoice)selected.push_back(v);I35 pre{};for(int t=0;t<35;t++){for(int j:selected)pre[t]+=rr[j].T[t];for(int i:tc[t])pre[t]+=d[i];for(int e:te[t])pre[t]-=2*X[e];}
 for(auto const&H:it->second){bool good=true;for(int t=0;t<35;t++){int val=pre[t];for(int j:H)val+=rr[j].T[t];if(val<k){good=false;break;}}if(!good)continue;tgood++;int n=selected.size();for(int j:H)selected.push_back(j);for(int e=0;e<21;e++)Ori[e]=o.edge[e];if(checkorientation(q))return true;selected.resize(n);}return false;}
bool margins(U41 const&o,int excess){signs0++;
 for(int i=0;i<7;i++){int g=3*k-ps[i]+3*(baseS[i]+maxLC)+2*b-2*z-2*o.deg[i]+cur->deg[i]-3*(sig[i]-k);possible[i].clear();
  for(int L=0;L<=maxLC;L++){int u=g-3*L;for(int flag=0;flag<2;flag++){if(fixed_q && flag!=int(i==edgeP[fixed_mark][0]||i==edgeP[fixed_mark][1]))continue;int v=u-(k-h)*flag;if(v%5 || v<0 || v/5>o.deg[i])continue;possible[i].push_back({L,flag,v/5});}}if(possible[i].empty())return false;}
 auto rec=[&](auto&&self,int i,int la,int yy,int w,int mark)->bool{if(la>totalLC||yy>b||w>2||w+7-i<2)return false;if(i==7)return la==totalLC&&yy==b&&w==2&&actual(o,excess,mark);for(auto a:possible[i]){missV[i]=a.a;y[i]=a.yy;if(self(self,i+1,la+a.a,yy+a.yy,w+a.flag,mark|(a.flag<<i)))return true;}return false;};return rec(rec,0,0,0,0,0);}
void orientTokens(int j,U41 const&o,int e,int prev){if(got)return;if(j==ys.size()){margins(o,e);return;}auto &v=tokens[ys[j]];for(int x=(j&&ys[j]==ys[j-1]?prev:0);x<=1;x++){int i=v.rows[x];jchoice.push_back(i);for(int k=0;k<7;k++)baseS[k]+=v.ones[x][k];orientTokens(j+1,o,e,x);for(int k=0;k<7;k++)baseS[k]-=v.ones[x][k];jchoice.pop_back();}}
void tokenframe(){frames0++;fixedRows.clear();ys.clear();baseS={};Bp={};ps={};U16 key=(k%2)?targetKey:0;
 for(int id:ordTok){auto&t=tokens[id];key^=t.sy;for(int e=0;e<21;e++)Bp[e]+=t.pairs[e];if(t.ty!=5){for(int j=0;j<7;j++)baseS[j]+=t.ones[0][j];fixedRows.push_back(t.canon);}else ys.push_back(id);}
 for(int e=0;e<21;e++)ps[edgeP[e][0]]+=Bp[e],ps[edgeP[e][1]]+=Bp[e];
 fixed_q=(k-h)%2!=0;for(int q=fixed_q?0:-1;q<(fixed_q?21:0);q++){fixed_mark=q;if(q>=0&&mode && bool(edgeP[q][0]==0)!=(mode==1))continue;for(auto const&p:PX){if(q>=0&&(p.nz>>q&1))continue;cur=&p;int slot=key^p.syn^(q<0?0:sw[q]);for(auto const&o:groups[slot]){og0++;orientTokens(0,o,-2,0);if(got)return;}}}}
vector<int>seqt;
void tokenRec(int k,vector<int>const&G){if(k==seqt.size()){tokenframe();return;}int t=seqt[k],lo=k&&seqt[k-1]==t?ordTok.back():-1;for(int id:typ[t])if(id>=lo){bool ok=true;for(int g:G)if(tg[g][id]<id){ok=false;break;}if(!ok)continue;vector<int>H;for(int g:G)if(tg[g][id]==id)H.push_back(g);ordTok.push_back(id);tokenRec(k+1,H);ordTok.pop_back();if(got)return;}}
int main(int ac,char**av){assert(ac==2||ac==3);init();setup_tokens();I21 w;w.fill(1);targetKey=gr21(w);ifstream in(av[1]);while(in>>name>>k>>h){for(int&i:cnt)in>>i;in>>mode;assert(in && 0<=mode&&mode<=2);setup();if(mode)sig[0]++;assert(h<k&&P<=6);buildO();buildHi();buildP();seqt.clear();for(int t:{4,3,5})for(int i=0;i<cnt[t];i++)seqt.push_back(t);if(ac==3){ordTok.clear();ifstream f(av[2]);int j;while(f>>j)ordTok.push_back(tkid.at(j));assert(ordTok.size()==seqt.size());tokenframe();ordTok.clear();}else {vector<int> G;B a;a.fill(1);a[0]=-4;int s=idx[a];for(int g:rootG)if(!mode||act[g][s]==s)G.push_back(g);assert(G.size()==(mode?720:5040));tokenRec(0,G);}cout<<"COMPLETE "<<name<<' '<<(got?"YES":"NO")<<" P "<<P<<" T "<<T<<" frames "<<frames0<<" Ographs "<<og0<<" orientations low "<<signs0<<" marginal-pass "<<ydone<<" native-cut "<<xgood<<" trip-pass "<<tgood<<" orientations "<<orient<<endl;frames0=og0=signs0=ydone=xgood=tgood=0;}return 0;}
