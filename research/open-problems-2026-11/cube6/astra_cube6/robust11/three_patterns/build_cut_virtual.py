from pathlib import Path
from ast import literal_eval
from itertools import combinations
p=Path(__file__).resolve().parent
s=(p/'fixed_cut_one_mitm.cpp').read_text()
def rep(a,b):
 global s
 assert a in s,a;s=s.replace(a,b)
rep('int bin[10][10]','int bin[10][10]') 
rep('S marks[10][10],target,offset;','S marks[10][10],target,offset;vector<S>virt;int ga,gb;')
rep('template<class F>void options(int i,bool c,F cb){int k','template<class F>void options(int i,bool c,F cb){if(i==10){assert(!c);for(uint32_t j=0;j<virt.size();j++)cb(Item{virt[j],j});return;}int k')
rep('uint32_t picks[10]','uint32_t picks[11]')
rep('void emit(vector<int>const&left,U g){','U cntg(int i){return i==10?virt.size():combos(sz[i],mult[i]);}\nvoid emit(vector<int>const&left,U g){')
rep('U n=combos(sz[*j],mult[*j]);','U n=cntg(*j);')
rep("o<<'\\n';npos++;","o<<' '<<64+picks[10]<<'\\n';npos++;")
rep('for(int j=0;j<10;j++){picks[j]=0;if(combos(sz[j],mult[j])==1){offset=add(offset,value(j,decode(sz[j],mult[j],0)));continue;}active.push_back(j);U n=combos(sz[j],mult[j]);','for(int j=0;j<11;j++){picks[j]=0;if(cntg(j)==1){offset=add(offset,j==10?virt[0]:value(j,decode(sz[j],mult[j],0)));continue;}active.push_back(j);U n=cntg(j);')
rep('U t=combos(sz[g],mult[g]);','U t=cntg(g);')
rep('double v=double(t)/ord[sz[g]][mult[g]];','double v=g==10?1.:double(t)/ord[sz[g]][mult[g]];')
rep('}}int n;f>>n;','}}int nv;f>>nv>>ga>>gb;virt.resize(nv);for(auto&v:virt)read(f,v);int n;f>>n;')
rep('assert(e[0]+3==e[3]&&e[1]+2==e[2]);','assert(e[0]+ga==e[3]&&e[1]+gb==e[2]);')
(p/'cut_virtual_mitm.cpp').write_text(s)
pre=(p/'prep_one_pure.py').read_text();exec(pre[:pre.index(';E=')]);exec(pre[pre.index('def add('):pre.index('with(p/')].replace('F=(1,0,-1,0,0,1,1)','F=(1,0,1,0,0,0,0)'))
R={a[0]:a[2] for l in (p/'cut-mixed-unit-source.txt').read_text().splitlines()if(a:=literal_eval(l))}
def sig(c):
 z=(0,0,0,0,0)
 for j,s in Y.items():
  if sum(c[i]for i in range(6)if j>>i&1)==1:z=add(z,s)
 return z
rd={i:sig(c) for i,c in R.items()}; ii=0
while (p/f'cut-unit-f{ii}-specials.txt').exists():
 ls=(p/f'cut-unit-f{ii}-specials.txt').read_text().splitlines();E=sorted(set(tuple(map(int,l.split()[11:]))for l in(p/f'cut-unit-f{ii}-orbits.txt').read_text().splitlines()if l.startswith('N')))
 with(p/f'cut-unit-f{ii}-mitm.in').open('w')as f:
  print(*t,file=f)
  for g in G:
   print(len(g),file=f)
   for j in g:print(j,*Y[j],file=f)
  ga=E[0][3]-E[0][0]if E else 0;gb=E[0][2]-E[0][1]if E else 0;print(len(ls),ga,gb,file=f)
  for l in ls:
   z=(0,0,0,0,0)
   for i in map(int,l.split()):z=add(z,rd[i])
   print(*neg(z),file=f)
  print(len(E),file=f)
  for es in E:print(*es,file=f)
 print('family',ii,'profiles',len(E),'virtual options',len(ls),flush=True);ii+=1
