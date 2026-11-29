from pathlib import Path
from tempfile import TemporaryDirectory
import sys,json,subprocess,os,numpy as np
p=Path(__file__).resolve().parent;k,r=13,32;env={**os.environ,'TARGET_K':'13','TARGET_M':'32'};o=Path(sys.argv[1]);o.mkdir(exist_ok=True);t=p/'k13m32';subprocess.run([sys.executable,'-B',p/'reduce.py','13','32'],check=True)
J=json.loads((t/'jobs.json').read_text());srt=sorted(enumerate(J),key=lambda t:((t[1][3]*4+t[1][1]*1.3+t[1][2]+t[1][4]),t[0]));C=[]
def gen(n,i,c):
 if i==6:C.append(tuple(1-v for v in c+(n,)))
 else:
  for j in range(n+1):gen(n-j,i+1,c+(j,))
gen(5,0,());FN=p.parents[1]/'positive_real_spectrum/free-k13-m32.json'
for i,(f,a,b,c,e,B,T,h,g)in srt:
 assert h==12
 if (o/f'{i}.done').is_file():continue
 with TemporaryDirectory()as z:
  w=Path(z);hi=w/'hi';lo=w/'lo';u=w/'u';l=w/'l';u.write_text(f'{t/f} {a} {b} {c} {e} {B} {hi}\n');l.write_text(f'{t/f} {hi} {lo}\n')
  try:
   s=subprocess.run(['/tmp/euler-stricthigh-all',u],check=True,env=env,timeout=float(sys.argv[2]),stdout=subprocess.DEVNULL);s=subprocess.run(['/tmp/euler-strictlow-all',l],env=env,timeout=float(sys.argv[2])*5,stdout=subprocess.DEVNULL)
  except subprocess.TimeoutExpired:continue
  if s.returncode==7:
   z=list(map(int,next(v for v in lo.read_text().splitlines()if v.startswith('TRUE')).split('original ids')[-1].split()));R=[(1,C[j])for j in z];hh=[sum(sum(v[i]for i in range(6)if s>>i&1)==d for d,v in R)for s in range(64)];assert hh[0]==0 and hh[3]==12 and len(R)==32 and min(hh[s]for s in range(1,64)if s!=3)>=13;FN.write_text(json.dumps(dict(k=k,m=r,planes=R,actual_h=h,hits=hh,group=f'full numeric height12 case {i}'),separators=(',',':')));print('TRUE',i,flush=True);break
  assert s.returncode==0;hd=list(map(int,hi.read_text().splitlines()[0].split()));ll=lo.read_text().splitlines();assert len(ll)==hd[-1]+1 and ll[-1].startswith(f'COMPLETE 12 range 0 {hd[-1]} labels {hd[-2]}')and ll[-1].endswith('native systems zero');(o/f'{i}.done').write_text(json.dumps((i,hd,ll[-1])));print('NO',i,hd[-1],flush=True)
print('scope unit by 35-2h=11<12, jobs',len(J),'complete NO',len(list(o.glob('*.done'))),'yes',FN.exists(),flush=True)
