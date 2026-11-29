from collections import Counter
from pathlib import Path
import subprocess,tempfile,sys
h=Path(__file__).resolve().parent;D=h/'nine_disjoint'
def reports(d,pattern,tag):
 a=set();b=[];o=[]
 for f in d.glob(pattern):
  for l in f.read_text().splitlines(keepends=True):
   w=l.split()
   if not l.endswith('\n')or not w or not w[0].startswith(tag+'_'):continue
   k=int(w[0].split('_')[1]);b.append(k)
   if w[-1]=='NONE':a.add(k)
   else:o.append((k,w[-1]))
 return a,o
def main():
 for n,p in [('geometry_scan.log','60480'),('independent.log','3606 surviving raw'),('reduced.log','153'),('independent_iso.log','all 3606')]:assert 'PASS' in(D/n).read_text() and p in(D/n).read_text()
 assert sum(1 for _ in(D/'reduced.dat').open())==153;A,o=reports(D,'physical_?.log','nineD');B,o1=reports(D,'twin_?.log','nineD')
 assert A==set(range(153)) and not o
 print('PASS truly required original 30-vertex physical assignments exhausted for all 153 signed-positive-circuit/rank dictionaries. Reverse search independently completed',len(B),'of 153; open reversed calls',len(o1),'not counted for closure.',flush=True)
 if '--geometry'in sys.argv:
  with tempfile.TemporaryDirectory()as td:
   for nm,args in [('nine_disjoint_physical_independent',['charts.dat','decs.dat','survive.dat']),('nine_disjoint_iso_independent',['charts.dat','survive.dat','reduced.dat','provenance.dat'])]:
    e=Path(td)/nm;subprocess.run(['g++','-O3','-std=c++17',h/(nm+'.cpp'),'-o',e],check=True);subprocess.run([e,*[D/p for p in args]],check=True)
if __name__=='__main__':main()
