"""Short second proof from scratch; no Walsh partition program, cached catalogue or earlier exclusions. One congruence-weight input is independently evaluated on all 156 rows before use."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
from itertools import combinations_with_replacement as cw
from functools import reduce
from operator import xor
import sys,subprocess
p=Path(__file__).resolve().parent;inp=p/'dual-invariants.dat'
V=[s for s in range(1,64)if s!=3];E=list(cw(range(7),5));C=sorted({tuple(1-v.count(j)for j in range(7))for v in E})
def hit(c,x):return sum(c[j]for j in range(6)if x>>j&1)==1
def gamma(c):
 def h(v):return hit(c,min(v,127^v))
 return sum(h((1<<j)|3)-h(1<<j)for j in range(2,7))
U=[c for c in C if not hit(c,3)and gamma(c)==0];assert len(U)==156 and all(gamma(c)<=-2 for c in C if not hit(c,3)and c not in U)
assert {c for c in U}=={c for c in C if sum(c[:2])==0 and min(c[:2])>=-1 or sum(c[:2])==2 and min(c[2:])>=-1}
D={a[0]:a[3:] for l in inp.read_text().splitlines()[1:] if(a:=list(map(int,l.split())))};assert sorted(D)==V
for c in U:
 ar=[D[v]for v in V if hit(c,v)];assert reduce(xor,[a[0]for a in ar],0)==0
 assert sum(a[2]for a in ar)%12==0 and all(sum(a[i]for a in ar)==0 for i in(3,4))
 assert all(sum((a[1]>>(4*j))&15 for a in ar)%5==0 for j in range(6))
# If exactly one singleton mark then weight budget exhausted; outside A would gamma=-1, impossible. Inside A leaves zero gamma, all double; GF2 rules out all these exact vectors.
basis={}
def red(x):
 while x and x.bit_length()in basis:x^=basis[x.bit_length()]
 return x
for c in U:
 v=red(sum(1<<x for x in V if hit(c,x)))
 if v:basis[v.bit_length()]=v
assert len(basis)==44 and red(1<<1) and red(1<<2);print('PASS zero-hole geometry; 156 native double-unit columns, all explicit invariants and original GF2 singleton cases.',flush=True)
def run(*a,**kw):return subprocess.run([str(x)for x in a],check=True,**kw)
with TemporaryDirectory()as z:
 t=Path(z);copy2(p/'mark_orbits.py',t)
 for s in ('marks','blocks'):run('g++','-std=c++17','-O3',p/f'{s}.cpp','-o',t/s)
 for k,nt,labels in [(26,10,335),(14,25,1708)]:
  with(t/f'marks{k}.lst').open('w')as out:run(t/'marks',inp,k,stdout=out)
  os=run(sys.executable,'-B',t/'mark_orbits.py',k,capture_output=True,text=True).stdout
  assert f'allowed strict patterns {k} labelled {labels} orbits {nt}'in os
  b=run(t/'blocks',t/f'orbits{k}.lst',k,capture_output=True,text=True).stdout
  print(os.splitlines()[0],b,end='');assert f'TOTAL {k} patterns {nt} four-moment survivors 0'in b
 # A planted source that needs both high types and permits lower rows, no longer of target form k=26.
 def sh(c):return tuple(sorted((1-t for t in c if t!=1),reverse=True))
 vs=[(3,2),(2,2,1),(3,1,1),(2,1,1,1),(1,1,1,1,1)]
 deck=[next(c for c in U if sh(c)==v)for v in vs];marks=[x for c in deck for x in V if hit(c,x)]
 q=t/'plant.txt';q.write_text(' '.join(map(str,marks))+'\n'+' '.join(map(str,marks+[1]))+'\n');s=run(t/'blocks',q,0,capture_output=True,text=True).stdout;print(s,end='');lines=s.splitlines();assert int(lines[0].split()[-1])>0 and int(lines[1].split()[-1])==0
 print('PASS comparable planted target with five true types survives, changing one point is rejected; independent strict G0(26) and G0(14) lower exclusions.')
