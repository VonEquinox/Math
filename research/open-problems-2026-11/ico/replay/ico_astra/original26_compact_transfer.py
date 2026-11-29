"""Any true <=14 off-plane points touching 26 natives extends to real T with <=18 vertices and <=4 on-section vertices by adding the <=4 missed natives. With <=3 genuine failures known min20. The four-failure real classification forces unique 5+8: all thirteen canonical endpoint groups nonempty, and each actual point serves at most one group per side. Thus sorted p>=5 and q>=8. Witness exact when (p,q) dominates (5,8)."""
from pathlib import Path
import tempfile,subprocess,sys
h=Path(__file__).resolve().parent
def go(k,num):
 src=(h/'eight_shared_native_mark_cuts.cpp').read_text().replace('if(p==1)ans=min(ans,q);','if(t<=14&&(p<5||q<8))ans=min(ans,25);if(p==1)ans=min(ans,q);')
 with tempfile.TemporaryDirectory()as tmp:
  t=Path(tmp);f=t/'p.cpp';f.write_text(src);e=t/'a';subprocess.run(['g++','-O3','-std=c++17',f,'-l:libz3.so.4','-o',e],check=True)
  with(h/'eight_native_circuit_grid.dat').open()as fi,(h/f'eight_native_shared_cap26_{k}.dat').open('w')as fo:subprocess.run([e,str(k),str(num),'600','12'],stdin=fi,stdout=fo,check=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
