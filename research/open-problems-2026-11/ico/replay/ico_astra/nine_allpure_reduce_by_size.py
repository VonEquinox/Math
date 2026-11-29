"""Lossless bounded-memory master census, partitioned by the invariant N=#positive source circuits. Actual eleven-slot permutations are verified in each part; distinct parts cannot be isomorphic. The first-party atlas order and signed-provenance pair (physical chart, decoration) are preserved exactly. At most one full (39,664 chart) rank backup is materialized temporarily."""
import sys,subprocess
from pathlib import Path
import tempfile
h=Path(__file__).resolve().parent;O=h/'nine_allpure'
def run():
 T=O/'byN';T.mkdir(exist_ok=True)
 with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as td:
  t=Path(td);ff=[(t/f'raw{n}').open('w')for n in range(44)]
  for l in(O/'allrows.dat').open():
   n=int(l.split(maxsplit=6)[4]);assert 30<=n<=43;ff[n].write(l)
  for f in ff:f.close()
  x=0;ct=0
  with (T/'all.dat').open('w')as out,(T/'provenance.dat').open('w')as pv:
   for n in range(30,44):
    rd=T/f'n{n}.dat';q=t/'pr'
    v=subprocess.run(['/tmp/ico9sixpure/smallIso',h/'nine_nondouble/charts.dat',t/f'raw{n}',rd,q,t/'rank'],capture_output=True,text=True,check=True);assert 'PASS' in v.stdout;print(n,v.stdout.strip(),flush=True)
    a=0
    for l in rd.open():
     i,s=l.split(maxsplit=1);assert int(i)==a;print(x+a,s,end='',file=out);a+=1
    for l in q.open():
     i,b,c=map(int,l.split());print(x+i,b,c,file=pv);ct+=1
    x+=a
  first=t/'rank';assert first.read_bytes()==(h/'nine_one_opp/rankcharts.dat').read_bytes()
 print('PASS fully joined all pure nine-orientation width11 source records',ct,'distinct full eleven-slot rank/support tables',x,flush=True)
if __name__=='__main__':run()
