"""Rebuild the geometric proof for 16 incl. graph enumeration, precise indigenous ray/ideal comparison maps, 2x4 anchor source quotient and pure directed-label exhaustion. The <=three-defect lower target is an independently verified previous theorem; --deep replays it as well."""
from pathlib import Path
from original16_direct_geometry import build
from tempfile import TemporaryDirectory
import subprocess,sys,os
h=Path(__file__).resolve().parent
def run(*a,**kw):return subprocess.run(list(map(str,a)),check=True,**kw)
def main():
 with TemporaryDirectory(prefix='ico4min17')as d:
  t=Path(d);build(t);run(sys.executable,h/'verify_original17_standalone.py')
  for sr,ex in [('original16_patterns.cpp','pat'),('original16_graph_reverse.cpp','reverse'),('original16_pure_swap.cpp','pure')]:run('g++','-O3','-std=c++20',h/sr,'-o',t/ex)
  for z,p in ((4,3),(4,4),(4,5),(4,6),(5,4),(5,5),(6,4),(6,5)):
   f=t/f'original16_graph_{z}_{p}.dat';run(t/'pat',z,p,f,1);run(t/'reverse',z,p,f);assert f.read_bytes()==(h/f.name).read_bytes()
  from original16_final_graphs import program
  records=[];partial=0
  for f in sorted(t.glob('original16_graph_*.dat')):
   for l in f.read_text().splitlines():
    p,q,*c=map(int,l.split());w,(tr,ss,rr,cc,rs,cs)=program(p,q,c);partial+=rr+cc<p+q;records.append(' '.join(map(str,[len(records),p,q,len(ss),*[v for a in ss for v in a]])))
  assert len(records)==669 and partial==5;f=t/'prog';f.write_text('\n'.join(records)+'\n');out=run(t/'pure',t/'maps',t/'seeds',f,-1,capture_output=True,text=True).stdout;print(out,flush=True);assert 'shapes 669' in out and 'surviving 0 chart classes 0'in out
  # Also independently recheck m=15 and broader small-defect threshold as referenced.
  if '--deep'in sys.argv:run(sys.executable,h/'verify_transverse_minimum.py','--full');run(sys.executable,h/'verify_original_fifteen_reverse.py')
 print('PASS unrestricted real four-dimensional minimum m4(P)=17. No global eleven-facet claim.',flush=True)
if __name__=='__main__':main()
