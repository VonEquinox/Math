from pathlib import Path
s=Path('mod3_join.cpp').read_text()
i=s.index('struct Decorated');s=s[:i]+'''struct StatF{int n=0;A d{};array<int,21>c{};StatF(){}explicit StatF(const V&y){for(int v:U63){n+=y[v];for(int i=0;i<7;i++)if(v>>i&1)d[i]+=y[v];for(int j=0;j<21;j++)if((v2[j]&v)==v2[j])c[j]+=y[v];}}};array<unsigned,7> starEdges;void parityInit(){for(int i=0;i<7;i++)for(int j=0;j<21;j++)if(v2[j]>>i&1)starEdges[i]|=1u<<j;}
''' +s[i:]
s=s.replace('struct Decorated{De d;','struct Decorated{StatF stat;De d;')
s=s.replace('e.sy=code(e.y);','e.stat=StatF(e.y);e.sy=code(e.y);')
s=s.replace('ct.hs++;trit w{};A ww{};for(int s:h){auto&c=cm[s>>8][s&255];','ct.hs++;trit w{};V hf{};A ww{};for(int s:h){auto&c=cm[s>>8][s&255];for(int a:c.on)hf[a]++;')
s=s.replace('vector<int>st;canon(h,&st);','StatF hs(hf);vector<int>st;canon(h,&st);')
key='if(!ok||lo>2*q.B||hi<2*q.B)continue;auto x=add(w,d.sy);'
rep='''if(!ok||lo>2*q.B||hi<2*q.B)continue;unsigned Ebar=0;int N=d.stat.n-hs.n+q.B+q.C;assert(N%8==0);for(int j=0;j<21;j++){int e=v2[j],a=bpos(e),b=bpos(e^(1<<a));int D=d.stat.d[a]-hs.d[a]+diff[a]+d.stat.d[b]-hs.d[b]+diff[b],ww=N-2*D+4*(d.stat.c[j]-hs.c[j]);if(ww%4){ok=false;break;}if((ww/4)&1)Ebar|=1u<<j;}if(!ok)continue;auto x=add(w,d.sy);'''
assert key in s;s=s.replace(key,rep)
key='ct.degkeys++;for(auto pp:gr.arr){if(pp->used&d.badE)continue;auto v=add(left,pp->tt);'
rep='''ct.degkeys++;unsigned star=Ebar;A td;for(int i=0;i<7;i++){if(gr.d[i]&1)star^=starEdges[i];td[i]=gr.d[i]+diff[i];}for(auto pp:gr.arr){if(pp->used&d.badE)continue;unsigned pe=star;for(int j=0;j<q.B;j++)pe^=1u<<pp->edges[j];if(__builtin_popcount(pe)>3*q.C)continue;bool lp=true;for(int i=0;i<7;i++){int v=__builtin_popcount(pe&starEdges[i]);if((v&1)||v>2*td[i]){lp=false;break;}}if(!lp)continue;auto v=add(left,pp->tt);'''
assert key in s;s=s.replace(key,rep).replace('setup();Lw::init();initMaps();ifstream in','setup();Lw::init();initMaps();parityInit();ifstream in')
Path('mod3_bal.cpp').write_text(s)
