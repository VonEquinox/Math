"""Rebuild the unobstructed four-dimensional 17-extremizer classification. The default verifies complete independent proof logs, the geometric positive certificate, and the all-19 exact height catalogue. --deep regenerates both graphs, the direct exterior-pole/golden proof, all nineteen real projective strata and the fixed four-body's DRAT proof."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys,subprocess,json,inspect
h=Path(__file__).resolve().parent;d=h/'original17_many_native'
def cmd(a):subprocess.run(a,check=True)
def main(deep=False):
 from original16_exact_finish import P,E
 pp="\n".join(" ".join(str(w)for a in v for w in a)for v in [*P,*E])+"\n";assert pp==(d/"physical-PE.dat").read_text()
 from verify_original17_xc12 import verify
 for f,s in [('graph_reverse.log','distinct'),('ind-mod4.log','modular candidate leaves 205230'),('ind-mod3.log','modular candidate leaves 0'),('ind-decode.log','UNRESOLVED wildcard records (not expanded) 0'),('ind-exact.log','inputs 205230 affirmative fully or partly placed 0'),('exact_84816_direct.log','inputs 84168 affirmative fully or partly placed 0')]:
  if f=='graph_reverse.log':assert (d/f).read_text().count('physical survivor sets identical')==9
  else:assert s in(d/f).read_text()
 entries=json.loads((d/'catalog.json').read_text());assert len(entries)==2282
 if deep:
  import original17_many_native_planner as plan
  from original16_direct_geometry import build
  from verify_original17_all_fourdef import fresh,get
  with TemporaryDirectory(prefix='ico17unique')as td:
   t=Path(td)
   def compile(name,src,extras=()):
    p=t/name;cmd(['g++','-std=c++17','-O3',src,*extras,'-o',p]);return p
   gp=compile('graphs',d/'patterns.cpp');gr=compile('reverse',d/'reverse.cpp')
   for z,p in [(7,4),(7,5),(6,3),(6,4),(6,5),(5,3),(5,4),(5,5),(5,6)]:
    fn=t/f'graph_{z}_{p}.dat';cmd([gp,str(z),str(p),fn,'1']);cmd([gr,str(z),str(p),fn]);assert fn.read_bytes()==(d/fn.name).read_bytes()
   plan.d=t;plan.plans();plan.seed3();build(t);assert (t/'maps').read_bytes()==(t/'maps3').read_bytes()
   for n in (3,4):assert (d/f'prog{n}.dat').read_bytes()==(t/f'prog{n}.dat').read_bytes()and (d/f'adj{n}.dat').read_bytes()==(t/f'adj{n}.dat').read_bytes()
   s3=compile('pure3',d/'pure3.cpp');s4=compile('pure4',d/'pure_dump.cpp');ex=compile('gold',d/'exact_physical.cpp',['-lgmpxx','-lgmp'])
   assert 'maximal partial plants surviving 0' in subprocess.check_output([s3,t/'maps3',t/'seeds3',t/'prog3.dat','-1'],text=True)
   cmd([s4,t/'maps',t/'seeds',t/'prog4.dat','-1',t/'candidates'])
   vv=subprocess.check_output([ex,d/'physical-PE.dat',t/'prog4.dat',t/'candidates','/dev/null','4'],text=True);assert 'inputs 84168 affirmative fully or partly placed 0'in vv;print(vv,flush=True)
  for D,n,r in get():fresh(D)
 cmd([sys.executable,h/'verify_original17_all_fourdef.py']);verify(deep)
 print('PASS real projective classification: every four-dimensional real 17-vertex polytope with the regular icosidodecahedron as an actual hyperplane section is the certified unique model. It has xc=12. Every intermediate four-dimensional section of an eleven-vertex polytope with this original section must have at least 18 vertices; original unrestricted xc=11/12 remains undetermined.',flush=True)
if __name__=='__main__':main('--deep'in sys.argv)
