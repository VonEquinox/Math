"""Recompute all maximal high-contact source extents at a different split prime, in reversed native-star order. For every large extent restore characteristic-zero row rank and no-genuine-residual containment before comparing the entire projected flat dictionary."""
from original18_five_rich_supports import *
import inspect,os,tempfile
def go(k,step):
 A,I,P=data();D=json.loads((h/'original18_five_defect_supports.json').read_text());orig=h/'original18_five_unconditional';out=h/'original18_five_second_menus';out.mkdir(exist_ok=True)
 with tempfile.TemporaryDirectory()as td:
  e=Path(td)/'e';subprocess.run(['g++','-O3','-std=c++17',h/'native_marked_star_flats.cpp','-o',e],check=True)
  ph=next(z for z in range(239)if(z*z-z-1)%239==0);ss=inspect.getsource(make).replace('p=251;x=118;',f'p=239;x={ph};').replace('range(30)if j not in D','reversed(range(30))if j not in D');ns={};exec(ss,make.__globals__,ns)
  done=0
  for d,o,r in D[k::step]:
   i=tuple(d);f='_'.join(map(str,i))+'_masks.json';ns['make'](i,A,I,P,out,e);T=json.loads((out/f).read_text());K=json.loads((orig/f).read_text());assert dict(T)==dict(K),i;done+=1
  print('PASS alternate p=239 support extents, independent all real rank recovery and complete physical high-menus exactly equal at',done,'orbits',flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
