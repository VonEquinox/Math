"""Only actual true-status normals have nonzero amplitude; consume verified independent metric-and-Gale models for that specific failure subset. Per-vertex group metric tests enlarge undetermined coordinates. A raw OPEN is never classified as excluded."""
from pathlib import Path
import os,sys,subprocess,json
from nine36_joint_status_ledger import collect
T=Path(__file__).resolve().parent/'nine_true_top';h,sh,nd,lim,num=map(int,sys.argv[1:]);M=json.load((T/f'activeModel36h{h}.json').open());C=M['model'];J={int(i):{int(x):y for x,y in v.items()}for i,v in M['jobs'].items()};XX=json.load((T/'run36.json').open());V={i:v for i,_,n,g,*v in XX if i in J};rem,_=collect();H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];todo=[];Q=set()
for f in T.glob('gm36_*.log'):
 for l in f.open():
  z=l.split()
  if z and z[-1]in('NONE','OPEN'):tag=z[0].split('_');Q.add((int(tag[1]),int(tag[2])))
for i,js in J.items():
 if i%nd!=sh:continue
 for F,j in js.items():
  if F not in rem.get(i,[]) or(i,F)in Q:continue
  u=C[j].splitlines();v=V[i];r=[f'gm36_{i}_{F} '+v[0].split(' ',1)[1],*v[1:],*u];assert len(u)==2
  # Favor all active 13 (or 12) actually fail, followed by the singleton-Gale and four-carrier statuses.
  w=(0 if F.bit_count()==h else 1,0 if u[1].startswith('5 ')else 1,len(rem[i]),-F.bit_count(),i,F)
  todo.append((w,r))
todo.sort();todo=todo[:num];print('actual no-assumption statuses planned',len(todo),'h/sh/n',h,sh,nd,'node limit',lim,flush=True);base=f'{h}_{sh}_{nd}_{lim}';
with(T/f'gm36_{base}.log').open('a')as f,(T/f'gm36_{base}.trace').open('a')as e:
 for k in range(0,len(todo),4):
  A=todo[k:k+4];subprocess.run(['/tmp/ico9sixpure/k6GaleOne9',str(lim),'8'],text=True,input='\n'.join(H+[str(len(A))]+[s for _,r in A for s in r])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=e,check=True)
