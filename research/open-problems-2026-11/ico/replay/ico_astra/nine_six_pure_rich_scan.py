"""Exhaust the root remaining z=0, exactly two same-direction positive doubles, seven singleton native axes, six geometric collinear triples. Work streams in tmpfs, reporting only compact status."""
from pathlib import Path
import sys,subprocess,time
h=Path(__file__).resolve().parent;O=Path('/tmp/ico9sixpure');O.mkdir(exist_ok=True)
def prep():
 s=(h/'nine_star9_strata.py').read_text().replace("O=h/'nine_star9'","O=O0").replace('len(s)>=3 and s[0]<=5 and any(all(v>>j&1 for v in L)for j in range(9))','nz==6 and len(s)>=3 and not any(all(v>>j&1 for v in L)for j in range(9))');a={'__name__':'mod','__file__':str(h/'nine_star9_strata.py'),'O0':O};exec(s,a);a['main']()
 fs=[(O/f'ch{i}.dat').open('w')for i in range(4)];C=[0]*4
 for i,l in enumerate((O/'charts.dat').open()):
  k=i%4;t=l.split(maxsplit=1)[1];print(C[k],t,end='',file=fs[k]);C[k]+=1
 for f in fs:f.close()
 print('PASS pure-double six-triplet nine charts nonconcurrent per shard',C,flush=True)
def run(k):
 while not(O/f'ch{k}.dat').exists():time.sleep(2)
 s=(h/'nine_two_rich_scan.py').read_text();a={'__name__':'mod','__file__':str(h/'nine_two_rich_scan.py')};exec(s,a);cpp=a['base']+a['main'];cpp=cpp.replace('if(s)return;','if(s||z)return;int n2=0;for(int j=0;j<9;j++){if(m[2*j]&&m[2*j+1])return;if(m[2*j]+m[2*j+1]==2)n2++;}if(n2!=2)return;');cpp=cpp.replace('if(h<10)','if(h<11)');p=O/f's{k}.cpp';p.write_text(cpp);e=O/f's{k}';subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,O/f'ch{k}.dat',O/f'rows{k}.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:run(int(sys.argv[1]))
