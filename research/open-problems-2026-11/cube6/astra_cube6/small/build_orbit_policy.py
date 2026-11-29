from pathlib import Path
s=Path('star_anchor.py').read_text();a=s.index('S6=list(');b=s.index('cm={}',a)
s=s[:a]+'''G=int(sys.argv[4]);E=[(i,j) for i in range(7) for j in range(i+1,7)];gdata=list(map(int,list(open('six7.graphs'))[G].split()));assert gdata[0]==G;es={E[i] for i in range(21) if (gdata[1]>>i)&1};gs=[]
for p in permutations(range(7)):
 if {tuple(sorted((p[i],p[j]))) for i,j in es}!=es:continue
 tr=tuple(vi[sum(1<<p[i] for i in range(7) if s>>i&1)] for s in V);gs.append(tr)
'''+s[b:]
s=s.replace('np.arange(720)','np.arange(len(gs))').replace('and g==4','and g==G')
Path('orbit_anchor.py').write_text(s)
s=Path('sig_search.cpp').read_text().replace('U layer[4]={};','U layer[64]={};int nl=0;').replace('int layerSum[4]={};','int layerSum[64]={};').replace('for(int a=1;a<=3;a++)layerSum[a]','for(int a=0;a<nl;a++)layerSum[a]');a=s.index('int r=0;for(int i=1;i<128;');b=s.index('\n',a)
s=s[:a]+'''int g0,h0,nO;ifstream oo(av[6]);oo>>g0>>h0>>nl>>nO;for(int i=0,j;i<nl;i++)oo>>j;for(int i=0;i<nl;i++)oo>>layer[i];int r=0;for(int i=1;i<128;i++)if(sz(i)<=3){pat.push_back(i);int t=0;while(t<nl&&!(layer[t]>>r&1))t++;assert(t<nl);rankV.push_back(t);r++;}
'''+s[b:]
s=s.replace('for(int t=0;t<S;t++){for(int j:groups[t])','for(int t=0;t<S;t++){for(int j:groups[t])for(int l=0;l<nl;l++)assert(sz(AS[j]&layer[l])==sz(AS[groups[t][0]]&layer[l]));for(int j:groups[t])')
Path('orbit_solver.cpp').write_text(s)
