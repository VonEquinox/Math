from pathlib import Path
from four_truecuts import D
import sys,subprocess
P=Path(__file__).resolve().parent
def run(dd,marked=0):
 d=Path(dd);d.mkdir(exist_ok=True,parents=True);x=[q>>1 for q in D if q.bit_count()<8];xx=sorted(set(x),key=lambda v:(-v.bit_count(),v));F=[]
 mp=sum(1<<((1<<i)-1 if i<4 else 14)for i in range(5)if marked>>i&1)
 for q in xx:
  if all((q&v!=q)or((q^v)&mp!=0)for v in F):F.append(q)
 print('real traces',len(D),'noncut maxima',len(F),flush=True);(d/'trace').write_text(''.join(str(q)+'\n'for q in F));e=d/'fourhi';subprocess.run(['c++','-std=c++17','-O2',P/'four16_highcut_catalog.cpp','-o',e],check=True);subprocess.run([e,d/'trace',d/'catalog',str(marked)],check=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)
