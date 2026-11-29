"""Faster arithmetic variant; same physical constructor but tables test every possible singleton orientation before expensive O-trial. Also supports odd or divisible-by-five mark losses."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'native_pairs.cpp').read_text()
s=s.replace('struct Gate{int a,flag,yy;};array<vector<Gate>,7>possible;',"""struct Gate{int a,flag,yy;};struct GT{int n;Gate v[12];};GT gt[14][512];array<GT const*,7>possible;
void prepGate(){assert(b<14&&maxLC<=4&&k<65&&z<80&&h<=k);for(int r=0;r<=b;r++)for(int w=-150;w<362;w++){GT &t=gt[r][w+150];t.n=0;for(int L=0;L<=maxLC;L++)for(int f=0;f<=1;f++){int u=w-3*L-(k-h)*f;if(u>=0&&u%5==0&&u/5<=r)t.v[t.n++]={L,f,u/5};}}}
int gx[7];inline GT const&lk(int i,int ysum,int r,int p){int u=gx[i]+3*ysum-2*r+p+150;assert(u>=0&&u<512);return gt[r][u];}
using W=uint64_t;W sex[7][8],cacheV[7][14][2];bool validV[7][14][2];int sy[64][7],kx[64][6],nsy;
void signsPre(int j,int prev,int code){if(j==ys.size()){for(int i=0;i<7;i++){sy[nsy][i]=baseS[i];int v=baseS[i];assert(0<=v&&v<=6);sex[i][v]|=W(1)<<nsy;}for(int i=0;i<j;i++)kx[nsy][i]=jchoice[i];nsy++;return;}auto&v=tokens[ys[j]];for(int w=j&&ys[j]==ys[j-1]?prev:0;w<=1;w++){jchoice.push_back(v.rows[w]);for(int i=0;i<7;i++)baseS[i]+=v.ones[w][i];signsPre(j+1,w,code);for(int i=0;i<7;i++)baseS[i]-=v.ones[w][i];jchoice.pop_back();}}
W okV(int i,int r,int p){if(validV[i][r][p])return cacheV[i][r][p];validV[i][r][p]=true;W a=0;for(int v=0;v<=ys.size();v++)if(lk(i,v,r,p).n)a|=sex[i][v];return cacheV[i][r][p]=a;}""")
o=s.index(' for(int i=0;i<7;i++){int g=3*k-ps[i]',s.index('bool margins'))
z=s.index(' auto rec=[&]',o)
s=s[:o]+""" for(int i=0;i<7;i++){int u=3*k-ps[i]+3*(baseS[i]+maxLC)+2*b-2*z-2*o.deg[i]+((E>>i)&1)+150;assert(u>=0&&u<512);possible[i]=&gt[o.deg[i]][u];if(!possible[i]->n)return false;}
"""+s[z:]
s=s.replace('for(auto a:possible[i]){','for(int c=0;c<possible[i]->n;c++){auto a=possible[i]->v[c];')
s=s.replace(' for(int ex=P?0:-1;ex<(P?21:0);ex++){int slot=key^(ex<0?0:sw[ex]);for(auto const&o:groups[slot]){og0++;orientTokens(0,o,ex,0);if(got)return;}}}',""" I7 basefix=baseS;bool fast=ys.size()<=6;int sign_count=0;
 if(fast){for(int i=0;i<7;i++){for(int v=0;v<=6;v++)sex[i][v]=0;for(int r=0;r<=b;r++)validV[i][r][0]=validV[i][r][1]=false;gx[i]=3*k-ps[i]+3*(baseS[i]+maxLC)+2*b-2*z;}baseS={};nsy=0;signsPre(0,0,0);assert(nsy>=1&&nsy<=64);baseS=basefix;}
 fixed_q=(k-h)%2!=0;
 for(int qm=fixed_q?0:-1;qm<(fixed_q?21:0);qm++){fixed_mark=qm;
 for(int ex=P?0:-1;ex<(P?21:0);ex++){if(ex>=0&&ex==qm)continue;int slot=key^(ex<0?0:sw[ex])^(qm<0?0:sw[qm]);
 for(auto const&o:groups[slot]){og0++;if(!fast){orientTokens(0,o,ex,0);if(got)return;continue;}int Em=ex<0?0:((1<<edgeP[ex][0])|(1<<edgeP[ex][1]));W cand=nsy==64?~W(0):(W(1)<<nsy)-1;for(int i=0;i<7&&cand;i++)cand&=okV(i,o.deg[i],(Em>>i)&1);while(cand){int g=__builtin_ctzll(cand);cand&=cand-1;for(int i=0;i<7;i++)baseS[i]=basefix[i]+sy[g][i];jchoice.clear();for(int i=0;i<ys.size();i++)jchoice.push_back(kx[g][i]);margins(o,ex);if(got)return;}baseS=basefix;jchoice.clear();}}}}""")
s=s.replace('assert((k-h)%2==0&&(k-h)%5&&P<=1);buildO();buildHi();','assert(h<k&&P<=1);buildO();buildHi();prepGate();')
(p/'native_pairs_lut.cpp').write_text(s)
