"""Apply actual complete width-11 four-section >=19 to original 8-direction signed and virtual contractions. Check mandatory true c=26 Pareto sorted shore budget too. Frozen complete prior input."""
from pathlib import Path
import inspect,subprocess,tempfile
import verify_eight_virtual_18only5 as v
h=Path(__file__).resolve().parent
def main():
 R=set(map(int,(h/'eight_0705_remaining.dat').read_text().split()));g=h/'eight_real19_ids.dat';g.write_text(' '.join(map(str,sorted(R)))+'\n')
 f=iter((h/'eight_native_circuit_grid.dat').open());D={}
 for l in f:
  a=list(map(int,l.split()));i=a[0];B=[tuple(map(int,next(f).split()[:3]))for k in range(8)]
  if i not in R:continue
  bad=any(p+z+q<19 or 30-z>=26 and all(min(p,q)<a or max(p,q)<b for a,b in [(1,26),(2,13),(4,12),(5,8)])for p,z,q in B);D.setdefault(i,[]).append(bad)
 Z={i for i,t in D.items()if all(t)};(h/'eight_real19_8axis.dat').write_text(' '.join(map(str,sorted(Z)))+'\n');print('complete native axes raw physical width19+26 frontier at 1226, all signed',sum(map(len,D.values())),'completely blocked',len(Z),flush=True)
 s=(h/'eight_virtual_18only5.cpp').read_text().replace('int req=away<=3?20:18','int req=away<=3?20:19');assert 'int req=away<=3?20:19'in s
 # Every axis must have >=19 *distinct real vertices*. Check before trying an angular chart.
 s=s.replace('if(cap>=req','if(cap>=req');a=s.index('int off=side[0]+side[2]');s=s[:a]+"""int low=min(side[0],side[2]),hi=max(side[0],side[2]);if(30-side[1]>=26&&!(low>=1&&hi>=26||low>=2&&hi>=13||low>=4&&hi>=12||low>=5&&hi>=8))continue;"""+s[a:];
 (h/'eight_virtual_real19.cpp').write_text(s)
 with tempfile.TemporaryDirectory()as t:
  e=Path(t)/'e';subprocess.run(['g++','-O3','-std=c++17',h/'eight_virtual_real19.cpp','-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',g,h/'eight_virtual_real19.dat'],check=True)
 src=inspect.getsource(v.run).replace('eight_virtual_18only5','eight_virtual_real19').replace('eight_virtual_real19_ids.dat','eight_real19_ids.dat');ns={};exec(src,v.__dict__,ns);ns['run']()
if __name__=='__main__':main()
