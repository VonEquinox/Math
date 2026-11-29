"""Beyond six triples: full original nine-direction source scan of every single tripled projective axis (pure or mixed) and every pair of opposite-sign doubles. Separate from seven-stratum all decorations. No geometric source conditions beyond already necessary requirements. For source two-mixed/triple strata outside this scan the prior 0-6-triplet, six-point lines, null-zero and concurrent-pencil theorems are already closed."""
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;D=h/'nine_intersect';L=h/'nine_nondouble';L.mkdir(exist_ok=True)
def prep():
 src=(h/'nine_star9_strata.py').read_text().replace("O=h/'nine_star9'","O=OUT").replace('len(s)>=3 and s[0]<=5 and any(all(v>>j&1 for v in L)for j in range(9))','nz>=7 and len(s)>=3 and s[0]<=5 and not any(all(v>>j&1 for v in L)for j in range(9))');e={'__file__':str(h/'nine_star9_strata.py'),'OUT':L,'__name__':'mod'};exec(src,e);e['main']()
 F=[(L/f'ch{k}.dat').open('w')for k in range(3)];A=[0]*3
 for l in (L/'charts.dat').open():
  ss=l.split();i=int(ss[0]);k=i%3;print(A[k],*ss,file=F[k]);A[k]+=1
 for f in F:f.close()
 import nine_two_rich_scan as sc
 src=sc.base+sc.main;src=src.replace('if(s)return;','if(s||z)return;int tri=0,mix=0;for(int j=0;j<9;j++){tri+=m[2*j]+m[2*j+1]==3;mix+=(m[2*j]&&m[2*j+1]);}if(!tri&&mix!=2)return;');src=src.replace('if(h<10)','if(h<11)').replace('ch>>ci>>old>>nz>>rich','ch>>ci>>old0>>old>>nz>>rich').replace('int ci,old,nz,rich','int ci,old0,old,nz,rich').replace('fo<<ci<<','fo<<old0<<');p=L/'scan.cpp';p.write_text(src);subprocess.run(['g++','-O3','-std=c++17',p,'-o',L/'scan'],check=True);print('PASS exact chart shards',A,flush=True)
def run(k):subprocess.run([L/'scan',L/f'ch{k}.dat',L/f'rows{k}.dat'],check=True)
def reduce():
 with (L/'allrows.dat').open('w')as f:
  for k in range(3):
   for l in (L/f'rows{k}.dat').open():f.write(l)
 subprocess.run([h/'nine_seven/reduce7',L/'charts.dat',L/'allrows.dat',L/'reduced.dat',L/'prov.dat',L/'rankcharts.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 elif sys.argv[1]=='--reduce':reduce()
 else:run(int(sys.argv[1]))
