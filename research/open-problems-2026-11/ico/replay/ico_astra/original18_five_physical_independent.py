"""Distinct literal normalized 32-coordinate endpoint vectors and F211 conservative real bases. Both RP1 opens and endpoints; check every RP2 crossing of ALL rate difference walls instead of only hull edges."""
from original18_five_endpoint_finish import *
import verify_original18_four_slopes_independent as vm
import original18_five_endpoint_finish as old
def main2(k,step):
 ns={};c=inspect.getsource(vm.comp).replace('if(x+y<=14)cout','if(x+y<=13)cout');exec(c,vm.__dict__,ns);compile2=ns['comp']
 s=inspect.getsource(old.solve).replace('ds=[str(len(Y))];','ds=[*(en(Sl[i][j])for j in range(30)for i in range(32)),str(len(Y))];')
 # Keep every open sample even if that particular value lies on an isolated vanishing residual: test each of the five forms on the whole pencil.
 y={};exec(s,old.__dict__,y);solve2=y['solve']
 A,I,P=data();Sl=prep(30)[0];D0=json.loads((h/'original18_five_defect_supports.json').read_text());d=h/'original18_five_independent_pivot'
 with tempfile.TemporaryDirectory()as tmp:
  t=Path(tmp);ex={n:compile2(t,n)for n in (4,5,6)};pl=t/'plane';p=t/'plane.cpp';p.write_text((h/'nearfull_grid_extremal_planes.cpp').read_text().replace('if(!nd||inc[i][l])','if(true)'));subprocess.run(['g++','-O3','-std=c++20','-I',h,'-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',p,'-o',pl],check=True)
  for D,_,_ in D0[k::step]:
   m='_'.join(map(str,D));f=d/(m+'_flats.json');solve2(tuple(D),f,A,I,P,Sl,ex,pl)
if __name__=='__main__':main2(*map(int,sys.argv[1:3]))
