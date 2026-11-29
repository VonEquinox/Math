"""Reconstruct all contraction exclusions from actual folded point sets, independently of the two-parameter incidence code, then check an integer terminal 7D price on every labelled direction using a 3+4 subset-sum scan."""
from pathlib import Path
from itertools import combinations
import json,sys,subprocess,os
P=Path(__file__).resolve().parent
E=list(combinations(range(8),2));cube=(1<<128)-2;CUT={e:sum(1<<s for s in range(1,128)if(s>>e[0]^s>>e[1])&1)for e in E}
def oracle(B,gs):
 F=set()
 for e in gs:
  diag=cube^CUT[e];F.add(diag);rep=[i for i in range(8)if i!=e[1]];cm={v:CUT[v]&diag for v in combinations(rep,2)};R=[h&diag for h in B];old={v for v,z in cm.items()if z in R};assert all(R.count(cm[v])==1 for v in old)
  for v,z in cm.items():
   if v in old or any(tuple(sorted((v[0],j)))in old and tuple(sorted((v[1],j)))in old for j in rep if j not in v):F.add(diag^z)
  for v in old:
   two=diag^cm[v];F.add(two);rem=[u for u in rep if u!=v[1]];masks={CUT[j]&two for j in combinations(rem,2)};assert len(masks)==15;assert sum(h&two==0 for h in B)==2
   t=[h&two for h in B]
   for z in masks:
    cnt=t.count(z);assert cnt<=2
    if cnt==2:F.add(two^z)
 return F
def replay(cert,dst,credit_goal=0,extraF=(),weight_floor=0,literal=(),activity=(),penalties=()):
 z=Path(dst);z.mkdir(exist_ok=True,parents=True);C=json.loads(Path(cert).read_text());g=C['g'];gs=[e for j,e in enumerate(E)if g>>j&1]
 H=[int(h)for h in C['H']];B=[CUT[e]for e in gs]+H;L=19-len(B);Y=C['y'];assert len(Y)==127 and min(Y)>=0 and max(Y)<=10000000
 goal=int(credit_goal)+sum(Y[i-1]*max(0,7-sum(h>>i&1 for h in B))for i in range(1,128));F=oracle(B,gs)|set(extraF)
 rows=[tuple(map(int,l.split()[:9]))for l in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]];rows=[t for t in rows if t!=(1,0,0,0,0,0,0,1,1)]+[(2,0,0,0,0,0,1,1,2)];assert len(set(rows))==5235
 if weight_floor:
  from seven19_harmonic_budget import filter_rows
  rows=filter_rows(rows,weight_floor)
 ip=z.parent/('replay-input-'+str(os.getpid()))
 with ip.open('w')as f:
  print(L,goal,len(rows),len(F),file=f);print(*Y,file=f)
  for v in F:print(v%2**64,v>>64,file=f)
  for r in rows:print(*r,file=f)
 exe=z.parent/('verify-7d-native-price-loss'if penalties else'verify-7d-native-price-activity'if activity else'verify-7d-native-price-literal'if literal else'verify-7d-native-price')
 if not exe.is_file():subprocess.run(['c++','-O3','-march=native','-std=c++17',P/'seven19_seed_price_full.cpp','-o',exe],check=True)
 cmd=[exe,ip]
 if literal or activity or penalties:
  lf=z.parent/('literal-bans-'+str(os.getpid()))
  lf.write_text(''.join(f'{v%(2**64)} {v>>64}\n'for v in sorted(literal)));cmd.append(lf)
 if activity or penalties:
  m,A=activity if activity else(0,(0,0,0,0));af=z.parent/('residual-active-mass-'+str(os.getpid()))
  af.write_text(f'{m}\n'+''.join(f'{v%(2**64)} {v>>64}\n'for v in A)+f'{len(penalties)}\n'+''.join(f'{v%(2**64)} {v>>64} {w}\n'for v,w in penalties));cmd.append(af)
 subprocess.run(cmd,check=True)
if __name__=='__main__':replay(*sys.argv[1:])
