"""One-big generic residual atlas using known exact all-real sign samples,
independent mask/circuit filter, and W-atlas actual source capacity."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
from tempfile import TemporaryDirectory
import json,subprocess
P=Path(__file__).resolve().parent
R=P.parent
# Replay all physical atlas vertices: only degree>=2 endpoints can be
# original shared slope points. For width cap b and k reusable true shapes,
# unshared shapes can give at most one target each.
atlas=json.loads((R.parent/'after_resume'/'rank5_all_real_graph_zeros.json').read_text())
Emax={k:[-1]*15 for k in (20,22,26,28,30)}
for E,Z,M in atlas:
 w=min(q[-1] for q in M);assert w in Emax
 G=Counter(q for a in E for q in a)
 V=sorted(q for q in G if G[q]>1)
 idx={q:i for i,q in enumerate(V)}
 Q=[0]*len(V)
 for a,b in E:
  if a not in idx or b not in idx:continue
  i,j=sorted((idx[a],idx[b]));assert not (Q[i]>>j&1)
  Q[i]|=1<<j
 A=[0]*(1<<len(V))
 for s in range(1<<len(V)):
  if s:
   u=s&-s;v=u.bit_length()-1;t=s-u
   A[s]=A[t]+(t&Q[v]).bit_count()
  k=s.bit_count()
  Emax[w][k]=max(Emax[w][k],A[s])
C=[[max((max(m-k+e for k,e in enumerate(Emax[w]) if e>=0 and k<=m)
         for w in Emax if w<=b),default=0) for m in range(32)] for b in range(32)]
print('physical width atlas induced max five by minimum width',
      {w:vals[:6] for w,vals in Emax.items()},flush=True)
assert max(C[-1][5],C[-1][4])==5

def functions(old,delim):
 p=R/(old+'.py');s=p.read_text().split(delim,1)[0]
 d={'__file__':str(p)}
 exec(s,d)
 return d
charts=[(0,10,[()])]
f=functions('t10_s3_four_singleton_9root','\nprint(\'every exact')
for z in (0,1):
 charts.append((z+1,9,sorted(v for h,v in f['B'].items() if h[:4].count(0)==z)))
f=functions('t10_s3_four_singleton_8root','\nB=set()')
charts.append((3,8,sorted({v for i,j in combinations_with_replacement(range(4),2) for v in f['samples4'](i,j).values()})))
f=functions('t10_s3_four_singleton_8root_external','\nwith tempfile')
charts.append((4,8,sorted(f['E'].values())))
f=functions('t10_s3_four_singleton_7root','\nB=set()')
B=set()
for u in combinations_with_replacement(range(4),3):
 Q={}
 for X in f['board'](*u):f['attach'](Q,X)
 B.update(Q.values())
charts.append((5,7,sorted(B)))
with TemporaryDirectory(prefix='ico_generic_1big_')as d:
 exe=Path(d)/'go';out=P/'generic_one_big_candidates.dat'
 subprocess.run(['g++','-O3','-std=c++17',P/'generic_one_big.cpp','-o',exe],check=True)
 s='\n'.join([' '.join(map(str,x))for x in C])+'\n'
 for tag,n,zz in charts:
  s+=f'{tag} {n} {len(zz)}\n'+'\n'.join(' '.join(map(str,z))for z in zz)+'\n'
 with out.open('w')as f:subprocess.run([exe],input=s,text=True,stdout=f,check=True)
