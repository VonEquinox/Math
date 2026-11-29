from pathlib import Path
from ast import literal_eval
p=Path(__file__).resolve().parent
s=(p/'pair_pure_upper.cpp').read_text()
def sub(a,b):
 global s
 assert a in s,a;s=s.replace(a,b)
sub('assert(ac==6);','assert(ac==7);')
sub('assert(census.size()==53);','assert(census.size()<=53);')
sub('vector<int>c;W w{};', '''ifstream normf(av[6]);int nv,nt;normf>>nv>>nt;vector<W>native(nv);for(auto&w:native){for(int j=0;j<64;j++){int z;normf>>z;for(int q:Q)w[q]+=z*pointW[j][q];}}assert(normf.good());
 vector<int>c;W w{};''')
sub('T=27;','T=nt;')
sub('int V[28],n=0;','int V[28],n=0,frame=-1;')
sub('assert(v>0&&v<64&&v!=3&&n<27);V[n++]=v;','if(v>=64){assert(frame<0);frame=v-64;}else{assert(v>0&&v!=3&&n<27);V[n++]=v;}')
sub('y=normal;int c6','assert(frame>=0&&frame<nv);y=native[frame];int c6')
(p/'crosscut_unit_upper.cpp').write_text(s);R={a[0]:a[2] for l in (p/'cut-mixed-unit-source.txt').read_text().splitlines()if(a:=literal_eval(l))};F=(1,0,1,0,0,0,0)
def hit(c,s):return int(sum(c[i]for i in range(6)if s>>i&1)==1)
for i,l in enumerate((p/'cut-unit-families.txt').read_text().splitlines()):
 ij,n,ec,nr,caps=literal_eval(l);L=[tuple(map(int,l.split()))for l in(p/f'cut-unit-f{i}-specials.txt').read_text().splitlines()];assert len(L)==nr and caps[0]<=3 and caps[1]<=6
 with(p/f'cut-unit-f{i}-normal.in').open('w')as f:
  print(len(L),26-len(ij),file=f)
  for h in L:print(*(0 if s in(0,3)else 11-hit(F,s)-sum(hit(R[j],s)for j in h) for s in range(64)),file=f)
