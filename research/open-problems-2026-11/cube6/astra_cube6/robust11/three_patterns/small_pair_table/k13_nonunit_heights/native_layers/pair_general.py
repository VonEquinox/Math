"""Exact pair switch decoder for any small P and 0 or 1 singleton surplus. No assumption of an unlabelled solution symmetry. Both controls and h8-height ledger use physical rows throughout."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'native_pairs.cpp').read_text()
hdr=(p/'paircore.hpp').read_text().replace('struct Row{','int mode=0;struct Row{').replace('sc==7*k','sc==7*k+int(mode!=0)')
(p/'paircore_general.hpp').write_text(hdr)
s=s.replace('#include "paircore.hpp"','#include "paircore_general.hpp"')
s=s.replace('struct Gate{','''struct PS{TinyE x{};Tiny deg{};U16 syn=0;uint32_t nz=0;};vector<PS>PX;PS const*cur;
void buildP(){PX.clear();PS t;auto f=[&](auto&&self,int l,int rest)->void{if(!rest){PX.push_back(t);return;}for(int v=l;v<21;v++){auto i=edgeP[v][0],j=edgeP[v][1];if(!t.x[v])t.nz|=1u<<v;t.x[v]++;t.deg[i]++;t.deg[j]++;t.syn^=sw[v];self(self,v,rest-1);t.syn^=sw[v];t.deg[i]--;t.deg[j]--;if(!--t.x[v])t.nz^=1u<<v;}};f(f,0,P);long long C=1;for(int i=1;i<=P;i++)C=C*(20+i)/i;assert(PX.size()==C);}
struct Gate{''')
s=s.replace('if(q==em)return false;','if(cur->x[q]|| (mode && bool(qm&1)!=(mode==1)))return false;')
s=s.replace('d[i]=k-(baseS[i]+maxLC-missV[i])','d[i]=sig[i]-(baseS[i]+maxLC-missV[i])')
s=s.replace('-(e==em);','-cur->x[e];')
s=s.replace('int E=excess==-1?0:(1<<edgeP[excess][0])|(1<<edgeP[excess][1]);','')
s=s.replace('+((E>>i)&1);','+cur->deg[i]-3*(sig[i]-k);')
a=s.index('int r=(u%5+5)%5;int flag;');b=s.index('if(possible[i].empty())',a)
s=s[:a]+'''for(int flag=0;flag<2;flag++){if(fixed_q && flag!=int(i==edgeP[fixed_mark][0]||i==edgeP[fixed_mark][1]))continue;int v=u-(k-h)*flag;if(v%5 || v<0 || v/5>o.deg[i])continue;possible[i].push_back({L,flag,v/5});}}'''+s[b:]
a=s.index(' for(int ex=P?0:-1;ex<(P?21:0);ex++)');b=s.index('\nvector<int>seqt;',a)
s=s[:a]+''' fixed_q=(k-h)%2!=0;for(int q=fixed_q?0:-1;q<(fixed_q?21:0);q++){fixed_mark=q;if(q>=0&&mode && bool(edgeP[q][0]==0)!=(mode==1))continue;for(auto const&p:PX){if(q>=0&&(p.nz>>q&1))continue;cur=&p;int slot=key^p.syn^(q<0?0:sw[q]);for(auto const&o:groups[slot]){og0++;orientTokens(0,o,-2,0);if(got)return;}}}}'''+s[b:]
s=s.replace('assert(in);setup();assert((k-h)%2==0&&(k-h)%5&&P<=1);buildO();buildHi();','''in>>mode;assert(in && 0<=mode&&mode<=2);setup();if(mode)sig[0]++;assert(h<k&&P<=6);buildO();buildHi();buildP();''')
s=s.replace('}else tokenRec(0,rootG);','''}else {vector<int> G;B a;a.fill(1);a[0]=-4;int s=idx[a];for(int g:rootG)if(!mode||act[g][s]==s)G.push_back(g);assert(G.size()==(mode?720:5040));tokenRec(0,G);}''')
(p/'native_pairs_general.cpp').write_text(s)
