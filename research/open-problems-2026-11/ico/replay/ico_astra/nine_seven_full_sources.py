"""Complete seven projective-collinear triple survivor atlas on nine native transverse directions, original width 11 six-dimensional section. There are no zero slots by the independently certified global zero exclusion. No assumptions on sign multiplicities; width>=19 intermed. Selection with six old points uses existing complete signed nine-direction projective localizations. Only necessary tests."""
from pathlib import Path
from itertools import combinations
import os,sys,subprocess
h=Path(__file__).resolve().parent;D=h/'nine_intersect';L=h/'nine_seven';L.mkdir(exist_ok=True)
def prepare():
 s=(h/'nine_star9_strata.py').read_text().replace("O=h/'nine_star9'","O=O0").replace('len(s)>=3 and s[0]<=5 and any(all(v>>j&1 for v in L)for j in range(9))','nz==7 and len(s)>=3 and not any(all(v>>j&1 for v in L)for j in range(9))');e={'__file__':str(h/'nine_star9_strata.py'),'O0':L,'__name__':'mod'};exec(s,e);e['main']();F={};C={}
 for l in (L/'charts.dat').open():
  q=l.split();group=(int(q[3]),int(q[0])%2)
  if group not in F:F[group]=(L/f'charts{group[0]}_{group[1]}.dat').open('w');C[group]=0
  print(C[group],*q,file=F[group]);C[group]+=1
 for v in F.values():v.close()
 assert all(k[0]in(4,7)for k in C);print('PASS seven exact triple charts selected by total 4 or 7 distinct rich lines',C,flush=True)
def build():
 import nine_two_rich_scan as s
 src=s.base+s.main;src=src.replace('if(s)return;','if(s||z)return;');src=src.replace('if(h<10)','if(h<11)')
 src=src.replace('ch>>ci>>old>>nz>>rich','ch>>ci>>old0>>old>>nz>>rich').replace('int ci,old,nz,rich','int ci,old0,old,nz,rich').replace('fo<<ci<<','fo<<old0<<')
 # Recheck all 4D quotient cuts including refined degree-19; real pattern treated as unbounded if not selected.
 p=L/'scan.cpp';p.write_text(src);subprocess.run(['g++','-std=c++17','-O3',p,'-o',L/'scan'],check=True)
def run(r,k):
 subprocess.run([L/'scan',L/f'charts{r}_{k}.dat',L/f'raw{r}_{k}.dat'],check=True)
def reduce(r):
 import itertools
 f=L/f'full{r}.dat'
 with f.open('w')as out:
  for k in range(2):
   for l in (L/f'raw{r}_{k}.dat').open():out.write(l)
 subprocess.run(['g++','-O3','-std=c++17',h/'nine_two_rich/reduce.cpp','-o',L/f'reduce{r}'],check=True);subprocess.run([L/f'reduce{r}',L/'charts.dat',f,L/f'reduced{r}.dat',L/f'provenance{r}.dat',L/f'rankcharts{r}.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prepare();build()
 elif sys.argv[1]=='--reduce':reduce(int(sys.argv[2]))
 else:run(*map(int,sys.argv[1:]))
