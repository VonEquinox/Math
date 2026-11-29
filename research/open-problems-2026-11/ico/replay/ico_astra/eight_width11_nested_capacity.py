"""Drop all at-least26 contact subgrids on <=14 source slots, all at-least25 on <=13. Specific to points inside one true eleven-vertex outer Q, via common extension of 32 original native facets. Not imposed on arbitrary geometric grids. Use entire true graph table; no data is lost from not checking larger source subsets."""
import eight_shared_native_shapes as v
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
h=Path(__file__).resolve().parent
def source():
 s=(h/'eight_shared_native_mark_cuts.cpp').read_text().replace('if(p==1)ans=min(ans,q);','if(t<=14)ans=min(ans,25);if(t<=13)ans=min(ans,24);if(p<=3&&q<=12||p==4&&q<=11||p<8&&q<8)ans=min(ans,25);if(p==1)ans=min(ans,q);')
 s=s.replace('if(ord%cnt!=start)continue;Solver','static set<int>used;static bool init=false;if(!init){ifstream f(av[5]);int i;while(f>>i)used.insert(i);init=true;}if(ord%cnt!=start||!used.count(id))continue;Solver');return s
def run(k,step):
 with TemporaryDirectory()as td:
  t=Path(td);f=t/'s.cpp';e=t/'a';f.write_text(source());subprocess.run(['g++','-O3','-std=c++17',f,'-l:libz3.so.4','-o',e],check=True)
  with(h/'eight_native_circuit_grid.dat').open()as fi,(h/f'eight_global_nested_capacity_{k}.dat').open('w')as fo:subprocess.run([e,str(k),str(step),'500','12',h/'eight_0705_remaining.dat'],stdin=fi,stdout=fo,check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
