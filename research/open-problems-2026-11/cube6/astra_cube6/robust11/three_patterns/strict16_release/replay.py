"""Source-only k16 comparison. Both proofs are decidable with C++17 and Python's standard library. Start with no scratch state / previous ledger."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree,copy2
from collections import Counter
from itertools import combinations_with_replacement as cw
from functools import reduce
from operator import xor
import sys,subprocess,json,os
p=Path(__file__).resolve().parent
def run(*v,**kw):return subprocess.run([str(x)for x in v],check=True,**kw)
def py(*v,**kw):return run(sys.executable,'-B',*v,**kw)
def cc(src,bin):return run('g++','-O3','-std=c++17',src,'-o',bin)
py(p/'verify16_two_ways.py')
B=json.loads((p/'strict-k16-m40.json').read_text())['planes']
assert len(B)==40 and all(d>0 and len(c)==7 and sum(c)==2*d for d,c in B)
v=[sum(sum(c[j]for j in range(6)if s>>j&1)==d for d,c in B)for s in range(64)]
assert v[0]==v[3]==0 and Counter(v[j]for j in range(1,64)if j!=3)=={16:30,17:20,18:12}
print('PASS raw integer unrestricted 39 vs forbidden 40 constructions.',flush=True)
U=[tuple(1-w.count(j)for j in range(7))for w in cw(range(7),5)];V=[v for v in range(1,64)if v!=3]
def hit(c,s):return sum(c[j]for j in range(7)if s>>j&1)==1
def gam(c):return sum(hit(c,3|1<<j)-hit(c,1<<j)for j in range(2,7))
C=[c for c in U if not hit(c,3) and gam(c)==0];assert len(C)==156 and all(gam(c)<=-2 for c in U if not hit(c,3) and c not in C)
D={x[0]:x[3:]for ln in(p/'one/dual-invariants.dat').read_text().splitlines()[1:]if(x:=list(map(int,ln.split())))};assert sorted(D)==V
for c in C:
 a=[D[s]for s in V if hit(c,s)];assert reduce(xor,(r[0]for r in a),0)==0 and sum(r[2]for r in a)%12==0 and all(sum(r[j]for r in a)==0 for j in(3,4))and all(sum((r[1]>>(4*j))&15 for r in a)%5==0 for j in range(6))
print('PASS all orthogonality tests on each native admissible double-unit.',flush=True)
with TemporaryDirectory()as tmp:
 t=Path(tmp);(t/'data').mkdir();(t/'proof').mkdir();copy2(p/'geometry/check_real_catalogue.py',t/'proof')
 cc(p/'geometry/maximal_real.cpp',t/'max');cat=t/'data/real_orbits6.tsv'
 with cat.open('w')as out:run(t/'max',6,stdout=out)
 py(t/'proof/check_real_catalogue.py')
 d=t/'one';copytree(p/'one',d);py(d/'rebuild57.py',cat);py(d/'h0_prep.py')
 cc(d/'h0_match.cpp',t/'marks');cc(d/'direct_five.cpp',t/'blocks')
 with(d/'h0-native-all.lst').open('w')as out:r=run(t/'marks',d/'dual-invariants.dat',d/'h0-fixed.input',stdout=out,stderr=subprocess.PIPE,text=True)
 assert 'all true fixed declarations 112 marked matches 77 distinct raw targets 71'in r.stderr;print(r.stderr.strip().splitlines()[-1],flush=True)
 py(d/'h0_orbits.py');br=run(t/'blocks',d/'h0-native-orbits.lst',16,'raw',capture_output=True,text=True).stdout;assert br.count('fourth-passes 0')==14 and 'TOTAL 16 patterns 14 four-moment survivors 0'in br
 print(br.strip().splitlines()[-1],flush=True)
 deck=[next(c for c in C if tuple(sorted((1-x for x in c if x!=1),reverse=True))==sh)for sh in[(3,2),(2,2,1),(3,1,1),(2,1,1,1),(1,1,1,1,1)]]
 y=[sum(hit(c,s)for c in deck)for s in range(64)];bad=y.copy();bad[1]+=1;pl=t/'planted';pl.write_text(' '.join(map(str,y))+'\n'+' '.join(map(str,bad))+'\n')
 q=run(t/'blocks',pl,0,'raw',capture_output=True,text=True).stdout.splitlines();assert int(q[0].split()[-1])>0 and int(q[1].split()[-1])==0;print('PASS native five-shape plant survives; false one-vertex perturbation rejected.',flush=True)
 w=t/'unit';copytree(p/'core',w);py(w/'reduce.py',16,39);X=w/'k16m39';Z=json.loads((X/'jobs.json').read_text());J=[j for j in Z if j[7]==0];assert len(J)==36
 cc(w/'src/high.cpp',t/'high');cc(w/'src/low.cpp',t/'low');env={**os.environ,'TARGET_K':'16','TARGET_M':'39'}
 up=t/'up';lo=t/'lo';up.write_text(''.join(f'{X/z[0]} '+' '.join(map(str,z[1:6]))+f' {t}/hi{i}\n'for i,z in enumerate(J)));lo.write_text(''.join(f'{X/z[0]} {t}/hi{i} {t}/ln{i}\n'for i,z in enumerate(J)))
 run(t/'high',up,env=env,stdout=subprocess.DEVNULL);run(t/'low',lo,env=env,stdout=subprocess.DEVNULL)
 col=Counter()
 for i,z in enumerate(J):
  hd=list(map(int,(t/f'hi{i}').open().readline().split()));lines=(t/f'ln{i}').read_text().splitlines();assert len(lines)==hd[-1]+1;line=lines[-1];assert line.startswith(f'COMPLETE 0 range 0 {hd[-1]} labels {hd[-2]}') and line.endswith('native systems zero')
  v=line.split();col.update(orbits=hd[-1],labels=hd[-2]);col.update({s:int(v[v.index(s)+1])for s in('marks','upper','terminal','nodes')})
 assert [col[s]for s in('orbits','labels','marks','upper','terminal')]==[127,8899,71412,482813,0],col
 print('PASS all-unit strict lower: 36 full frames;',dict(col),flush=True)
print('PASS native G(16)=39, G0(16)=40. All real maximal trace types and all multiplicities admitted.',flush=True)
