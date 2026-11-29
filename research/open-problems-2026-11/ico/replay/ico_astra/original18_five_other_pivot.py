"""Alternate prime, opposite equation/face ordering, reversed mark surplus and forced-slot shore priority; independent full-characteristic-zero physical terminal endpoint evaluator using active-zero supports rather than 32-vector equality."""
import inspect,subprocess,tempfile
import original18_five_independent_pivot as zz
from original18_five_independent_pivot import *
def run2(k,step):
 inp=h/'original18_five_unconditional';out=h/'original18_five_other_pivot';out.mkdir(exist_ok=True);D=json.loads((h/'original18_five_defect_supports.json').read_text())
 cs=(h/'native_height_shared_pivot_search.cpp').read_text().replace('int P=211','int P=241').replace('for(int p=4;p<=6;p++)dfs(all,all,25-3*p,25-3*(13-p),B{});','for(int p=6;p>=4;p--)dfs(all,all,25-3*(13-p),25-3*p,B{});')
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);f=t/'a.cpp';e=t/'a';f.write_text(cs);subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True)
  s=inspect.getsource(zz.make).replace('211','241').replace('-z[0].bit_count(),z[0]','-z[0].bit_count(),-z[0]').replace('v for m,H in items for v in H});','v for m,H in items for v in H},reverse=True);')
  ns={};exec(s,zz.__dict__,ns)
  for d,o,r in D[k::step]:
   m='_'.join(map(str,d));ns['make'](d,3+r,inp/(m+'_masks.json'),e,out)
 import original18_five_endpoint_finish as old
 s=inspect.getsource(old.main).replace("h/'original18_five_joint'","h/'original18_five_other_pivot'");n={};exec(s,old.__dict__,n);n['main'](k,step)
if __name__=='__main__':run2(*map(int,sys.argv[1:]))
