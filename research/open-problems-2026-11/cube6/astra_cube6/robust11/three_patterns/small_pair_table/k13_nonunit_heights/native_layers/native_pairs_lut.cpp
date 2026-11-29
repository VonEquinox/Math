// Use only when the uniform singleton target holds and all ordinary pairs have at most one surplus unit in TOTAL.
// This decoder neither hypothesizes T nor specifies any cut/41 orientations beforehand.
#include "paircore.hpp"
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
struct Gate{int a,flag,yy;};struct GT{int n;Gate v[12];};GT gt[14][512];array<GT const*,7>possible;
void prepGate(){assert(b<14&&maxLC<=4&&k<65&&z<80&&h<=k);for(int r=0;r<=b;r++)for(int w=-150;w<362;w++){GT &t=gt[r][w+150];t.n=0;for(int L=0;L<=maxLC;L++)for(int f=0;f<=1;f++){int u=w-3*L-(k-h)*f;if(u>=0&&u%5==0&&u/5<=r)t.v[t.n++]={L,f,u/5};}}}
int gx[7];inline GT const&lk(int i,int ysum,int r,int p){int u=gx[i]+3*ysum-2*r+p+150;assert(u>=0&&u<512);return gt[r][u];}
using W=uint64_t;W sex[7][8],cacheV[7][14][2];bool validV[7][14][2];int sy[64][7],kx[64][6],nsy;
void signsPre(int j,int prev,int code){if(j==ys.size()){for(int i=0;i<7;i++){sy[nsy][i]=baseS[i];int v=baseS[i];assert(0<=v&&v<=6);sex[i][v]|=W(1)<<nsy;}for(int i=0;i<j;i++)kx[nsy][i]=jchoice[i];nsy++;return;}auto&v=tokens[ys[j]];for(int w=j&&ys[j]==ys[j-1]?prev:0;w<=1;w++){jchoice.push_back(v.rows[w]);for(int i=0;i<7;i++)baseS[i]+=v.ones[w][i];signsPre(j+1,w,code);for(int i=0;i<7;i++)baseS[i]-=v.ones[w][i];jchoice.pop_back();}}
W okV(int i,int r,int p){if(validV[i][r][p])return cacheV[i][r][p];validV[i][r][p]=true;W a=0;for(int v=0;v<=ys.size();v++)if(lk(i,v,r,p).n)a|=sex[i][v];return cacheV[i][r][p]=a;}
bool actual(U41 const&o,int em,int qm){
 int i0=__builtin_ctz((unsigned)qm),i1=__builtin_ctz((unsigned)(qm&(qm-1)));int q=ep[i0][i1];if(q==em)return false;if(fixed_q&&q!=fixed_mark)return false;auto it=highmap.find(codeL(missV));if(it==highmap.end())return false;ydone++;
 for(int i=0;i<7;i++){d[i]=k-(baseS[i]+maxLC-missV[i])-b+o.deg[i];if(d[i]<0||d[i]>z||y[i]<0||y[i]>o.deg[i])return false;}
 if(accumulate(d.begin(),d.end(),0)!=2*z)return false;
 for(int e=0;e<21;e++){int i=edgeP[e][0],j=edgeP[e][1],w=Bp[e]+d[i]+d[j]+y[i]+y[j]-o.edge[e]-k+(e==q?k-h:0)-(e==em);if(w<0||w%2)return false;X[e]=w/2;}
 for(int i=0;i<7;i++){int s=0;for(int j=0;j<7;j++)if(j!=i)s+=X[ep[i][j]];if(s!=d[i])return false;}xgood++;
 // Construct all true physical tokens AFTER singleton mod5, h, pair parities, and cut graph pass.
 selected=fixedRows;for(int v:jchoice)selected.push_back(v);I35 pre{};for(int t=0;t<35;t++){for(int j:selected)pre[t]+=rr[j].T[t];for(int i:tc[t])pre[t]+=d[i];for(int e:te[t])pre[t]-=2*X[e];}
 for(auto const&H:it->second){bool good=true;for(int t=0;t<35;t++){int val=pre[t];for(int j:H)val+=rr[j].T[t];if(val<k){good=false;break;}}if(!good)continue;tgood++;int n=selected.size();for(int j:H)selected.push_back(j);for(int e=0;e<21;e++)Ori[e]=o.edge[e];if(checkorientation(q))return true;selected.resize(n);}return false;}
bool margins(U41 const&o,int excess){signs0++;int E=excess==-1?0:(1<<edgeP[excess][0])|(1<<edgeP[excess][1]);
 for(int i=0;i<7;i++){int u=3*k-ps[i]+3*(baseS[i]+maxLC)+2*b-2*z-2*o.deg[i]+((E>>i)&1)+150;assert(u>=0&&u<512);possible[i]=&gt[o.deg[i]][u];if(!possible[i]->n)return false;}
 auto rec=[&](auto&&self,int i,int la,int yy,int w,int mark)->bool{if(la>totalLC||yy>b||w>2||w+7-i<2)return false;if(i==7)return la==totalLC&&yy==b&&w==2&&actual(o,excess,mark);for(int c=0;c<possible[i]->n;c++){auto a=possible[i]->v[c];missV[i]=a.a;y[i]=a.yy;if(self(self,i+1,la+a.a,yy+a.yy,w+a.flag,mark|(a.flag<<i)))return true;}return false;};return rec(rec,0,0,0,0,0);}
void orientTokens(int j,U41 const&o,int e,int prev){if(got)return;if(j==ys.size()){margins(o,e);return;}auto &v=tokens[ys[j]];for(int x=(j&&ys[j]==ys[j-1]?prev:0);x<=1;x++){int i=v.rows[x];jchoice.push_back(i);for(int k=0;k<7;k++)baseS[k]+=v.ones[x][k];orientTokens(j+1,o,e,x);for(int k=0;k<7;k++)baseS[k]-=v.ones[x][k];jchoice.pop_back();}}
void tokenframe(){frames0++;fixedRows.clear();ys.clear();baseS={};Bp={};ps={};U16 key=(k%2)?targetKey:0;
 for(int id:ordTok){auto&t=tokens[id];key^=t.sy;for(int e=0;e<21;e++)Bp[e]+=t.pairs[e];if(t.ty!=5){for(int j=0;j<7;j++)baseS[j]+=t.ones[0][j];fixedRows.push_back(t.canon);}else ys.push_back(id);}
 for(int e=0;e<21;e++)ps[edgeP[e][0]]+=Bp[e],ps[edgeP[e][1]]+=Bp[e];
 I7 basefix=baseS;bool fast=ys.size()<=6;int sign_count=0;
 if(fast){for(int i=0;i<7;i++){for(int v=0;v<=6;v++)sex[i][v]=0;for(int r=0;r<=b;r++)validV[i][r][0]=validV[i][r][1]=false;gx[i]=3*k-ps[i]+3*(baseS[i]+maxLC)+2*b-2*z;}baseS={};nsy=0;signsPre(0,0,0);assert(nsy>=1&&nsy<=64);baseS=basefix;}
 fixed_q=(k-h)%2!=0;
 for(int qm=fixed_q?0:-1;qm<(fixed_q?21:0);qm++){fixed_mark=qm;
 for(int ex=P?0:-1;ex<(P?21:0);ex++){if(ex>=0&&ex==qm)continue;int slot=key^(ex<0?0:sw[ex])^(qm<0?0:sw[qm]);
 for(auto const&o:groups[slot]){og0++;if(!fast){orientTokens(0,o,ex,0);if(got)return;continue;}int Em=ex<0?0:((1<<edgeP[ex][0])|(1<<edgeP[ex][1]));W cand=nsy==64?~W(0):(W(1)<<nsy)-1;for(int i=0;i<7&&cand;i++)cand&=okV(i,o.deg[i],(Em>>i)&1);while(cand){int g=__builtin_ctzll(cand);cand&=cand-1;for(int i=0;i<7;i++)baseS[i]=basefix[i]+sy[g][i];jchoice.clear();for(int i=0;i<ys.size();i++)jchoice.push_back(kx[g][i]);margins(o,ex);if(got)return;}baseS=basefix;jchoice.clear();}}}}
vector<int>seqt;
void tokenRec(int k,vector<int>const&G){if(k==seqt.size()){tokenframe();return;}int t=seqt[k],lo=k&&seqt[k-1]==t?ordTok.back():-1;for(int id:typ[t])if(id>=lo){bool ok=true;for(int g:G)if(tg[g][id]<id){ok=false;break;}if(!ok)continue;vector<int>H;for(int g:G)if(tg[g][id]==id)H.push_back(g);ordTok.push_back(id);tokenRec(k+1,H);ordTok.pop_back();if(got)return;}}
int main(int ac,char**av){assert(ac==2||ac==3);init();setup_tokens();I21 w;w.fill(1);targetKey=gr21(w);ifstream in(av[1]);while(in>>name>>k>>h){for(int&i:cnt)in>>i;assert(in);setup();assert(h<k&&P<=1);buildO();buildHi();prepGate();seqt.clear();for(int t:{4,3,5})for(int i=0;i<cnt[t];i++)seqt.push_back(t);if(ac==3){ordTok.clear();ifstream f(av[2]);int j;while(f>>j)ordTok.push_back(tkid.at(j));assert(ordTok.size()==seqt.size());tokenframe();ordTok.clear();}else tokenRec(0,rootG);cout<<"COMPLETE "<<name<<' '<<(got?"YES":"NO")<<" P "<<P<<" T "<<T<<" frames "<<frames0<<" Ographs "<<og0<<" orientations low "<<signs0<<" marginal-pass "<<ydone<<" native-cut "<<xgood<<" trip-pass "<<tgood<<" orientations "<<orient<<endl;frames0=og0=signs0=ydone=xgood=tgood=0;}return 0;}
