from pathlib import Path
from collections import Counter
import subprocess,os,json,sys
p=Path(__file__).resolve().parent;T=p/'nine_true_top';V=json.load((T/'metricModels37.json').open());U={int(i):v for i,v in json.load((T/'fused_status37.json').open()).items()};X=json.load((T/'run37.json').open());sh,nd,cap=map(int,sys.argv[1:4]);extra=set(map(int,sys.argv[4:]));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];seen=set();jobs=[];f0=T/f'metricTrue37_{sh}.log';sol={s.split()[0]for s in f0.read_text().splitlines()if s.strip().endswith(' NONE')}if f0.exists()else set()
for i,_,n,ng,*row in X:
 if i in seen or i%nd!=sh or str(i)not in V or (i not in U and i not in extra):continue
 seen.add(i);S=V[str(i)];models=S['q'];h=len(models[0]);args=f'{len(models)} {h} '+' '.join(str(a)for M in models for v in M for a in v)
 for g in (U.get(i,[])or([2047]if i in extra else[])):
  tag=f'met37_{i}_{g}';
  if tag in sol:continue
  r=[tag+' '+row[0].split(' ',1)[1],*row[1:],args];jobs.append((0 if i in extra else 1,0 if S['exact']else 1,len(U.get(i,[])),i,g,r))
jobs.sort();print('scheduled',len(jobs),'sh',sh,flush=True)
with f0.open('a')as f,(T/f'metricTrue37_{sh}.trace').open('a')as e:
 for a in range(0,len(jobs),3):
  b=jobs[a:a+3];subprocess.run(['/tmp/ico9sixpure/k6JointMetricNative9',str(cap),'8'],input='\n'.join(H+[str(len(b))]+[s for *_,v in b for s in v])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),text=True,stdout=f,stderr=e,check=True)
