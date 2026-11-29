"""Inverse, mandatory-source branching in true-original native support matching. h=11 all short positive circuits are forced to genuine distinct failure vertices. At h=12,4+2+2+2+1+1 the two singleton lines are forced by the previously certified universal exclusion of the 4+2+2+2+1 genuine pattern. Fix a genuinely required source mark at vertex 0 using only the regular target's true symmetry. Full matching keeps all other possible source circuits, no omitted-before-anchor assumption. Optional marks are never exact-covered by this routine."""
from nine_six_pure_physical import h,D,L
from nine_four_split_stress import group
import subprocess,sys,json
def build():
 gg=group();src=(D/'physR.cpp').read_text();A=src.index('bool rec(M used,M pending)')
 G='int Tgroup[120][30]={'+','.join('{'+','.join(map(str,g))+'}' for g in gg)+'}; M mustNative=0;\n';src=src[:A]+G+src[A:]
 aa=src.index(' int lsave[386]');start=src.index(' // Simple Hall necessary')
 sym=src[start:aa];s0=''' vector<pair<int,int>> choices;int forced=-1;M fc=0;int win=10000,value=0;
 for(M z=mustNative&~used;z;z&=z-1){int s=__builtin_ctzll(z);M av=0;for(M u=pending;u;u&=u-1){int t=__builtin_ctzll(u);if(domAll[t]&bit(s))av|=bit(t);}if(!av)return false;int qual=0;for(M x=used;x;x&=x-1){int v=__builtin_ctzll(x);for(int k:sl[s][v])qual+=outT[k]?8:1;}if(sz(av)<win||(sz(av)==win&&qual>value)){win=sz(av);fc=av;forced=s;value=qual;}}
 if(forced>=0&&(win<=best+1||sz(used)<=3)){M take=fc;for(M z=fc;z;z&=z-1){int t=__builtin_ctzll(z);for(auto &g:Tgroup){bool fix=1;for(M u=(bit(n)-1)^pending;u;u&=u-1){int w=__builtin_ctzll(u);if(g[w]!=w){fix=0;break;}}if(fix&&g[t]<t&&(fc&bit(g[t]))){take^=bit(t);break;}}}for(M u=take;u;u&=u-1)choices.push_back({__builtin_ctzll(u),forced});}
 else {'''+sym+''' for(M z=d;z;z&=z-1)choices.push_back({target,__builtin_ctzll(z)});}
'''
 src=src[:start]+s0+src[aa:];old='for(M z=d;z;z&=z-1){int s=__builtin_ctzll(z);chosen[target]=s;';assert src.count(old)==1;src=src.replace(old,'for(auto turn:choices){target=turn.first;int s=turn.second;chosen[target]=s;')
 a=src.index('   for(int a=0;a<=dif');b=src.index('for(int t0=0;',a);src=src[:a]+'''   map<int,vector<int>> byPlane;for(M z=shortmask;z;z&=z-1){int s=__builtin_ctzll(z);byPlane[carrier[s]].push_back(s);}mustNative=0;vector<int>profile;for(auto &[p,v]:byPlane)profile.push_back(v.size());sort(profile.begin(),profile.end());if(sz(shortmask)==11)mustNative=shortmask;else if(profile==vector<int>({1,1,2,2,2,4})){for(auto &[p,v]:byPlane)if(v.size()==1)mustNative|=bit(v[0]);}assert(mustNative);int anc=__builtin_ctzll(mustNative);int sc=-1;for(M z=mustNative;z;z&=z-1){int s=__builtin_ctzll(z),q=0;for(M y=mustNative;y;y&=y-1){int ss=__builtin_ctzll(y);for(int k:sl[s][ss])q+=outT[k]?16:1;}if(q>sc){anc=s;sc=q;}}for(int a=anc;a==anc&&!yes&&!timeout0;a++){unused=all;dif=N-n;'''+src[b:]
 out=D/'invNative.cpp';out.write_text(src);subprocess.run(['g++','-O3','-std=c++17','-I',h,out,'-o',D/'invNative'],check=True)
def data():
 from nine_six_simple_profile import allrows
 from nine_six_certificate_coverage import R
 T={i for i,ix,g,d,n,t in allrows()if i in R and (sum(t)==11 or t==(1,1,2,2,2,4))};(L/'sixInv_needed.dat').write_text('\n'.join(map(str,sorted(T)))+'\n');print('fixed initial inverse branch pending compulsory native cases',len(T))
def launch(k,n,cap):
 s=(h/'nine_six_pure_physical.py').read_text().replace("str(D/'phys')","str(D/'invNative')").replace("dest=L/f'sixP_{k}.log'","dest=L/f'sixInv_{k}.log'");a=s.index(";env={'D0':D");ss="done|=(set(range(3387))-set(map(int,(L/'sixInv_needed.dat').read_text().split())));B=[];env=dict(";s=s[:a]+s[a:].replace(";env={'D0':D",";s=s.replace('B=[];env=dict(',"+repr(ss)+");env={'D0':D",1);env={'__file__':str(h/'nine_six_pure_physical.py'),'__name__':'a'};exec(s,env);env['run'](k,n,cap)
if __name__=='__main__':
 if len(sys.argv)==1:build();data()
 else:launch(*map(int,sys.argv[1:]))
