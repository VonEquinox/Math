from pathlib import Path
from refined_cnf import load,O,mul
import subprocess
h=Path(__file__).resolve().parent
S=load(False);z={(0,0):(0,0,0,0),(4,0):(1,0,0,0),(0,4):(1,0,1,0),(4,4):(1,0,2,0),(4,8):(1,0,3,0),(8,4):(1,0,1,1),(8,8):(1,1,2,0)};assert set(z)=={u for q in S for u in q}
for v,(b,x,y,k)in z.items():
 t=(4*b,0)
 for e,n in [((2,0),x),((0,1),y),((-1,2),k)]:
  for _ in range(n):t=mul(t,e)
 assert t==v
(h/'original_monomial_values.dat').write_text('\n'.join(' '.join(map(str,z[v]))for r in S for v in r)+'\n')
s=(h/'eight_ten_cone_physical.hpp').read_text().replace('bool gtest(M used){','#include "eight_private_monomial_gate.hpp"\nbool gtest(M used){');p=s.rfind('return true;}');assert p>0;s=s[:p]+s[p:].replace('return true;}','return mGate(priv);}',1);(h/'eight_cone_monomial.hpp').write_text(s)
s=(h/'gale_eightP_physical.cpp').read_text().replace('eight_ten_cone_physical.hpp','eight_cone_monomial.hpp').replace('gread();physRead();limit0','gread();physRead();mRead();limit0').replace('phtested=phkill=phfield=0;','phtested=phkill=phfield=0;monoCyc=monoOne=monoJoint=monoSub=monoScan=0;std::fill(mPrinted,mPrinted+4,false);').replace('<<N<<" ten-class-treatments "','<<N<<" monomial-cycle "<<monoCyc<<" monomial-overunit "<<monoOne<<" monomial-joint "<<monoJoint<<" monomial-joint-subunit "<<monoSub<<" monomial-scans "<<monoScan<<" ten-class-treatments "');(h/'gale_eightP_monomial.cpp').write_text(s);subprocess.run(['g++','-O3','-std=c++17',h/'gale_eightP_monomial.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_8mono'],check=True)
