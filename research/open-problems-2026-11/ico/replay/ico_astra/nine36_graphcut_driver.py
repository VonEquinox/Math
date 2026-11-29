from pathlib import Path
from itertools import combinations
import os,sys,subprocess,json
h=Path(__file__).resolve().parent;t=h/'nine_true_top';g,mod,cap=map(int,sys.argv[1:]);U=set(json.load((t/'pending36_final.json').open()));X={int(i):v for i,v in json.load((t/'exactstatus36.json').open()).items()};V={i:r for i,_,n,k,*r in json.load((t/'run36.json').open())};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];q=[];f=t/f'gcut36_{g}.log';done={a[0]for l in f.open()if(a:=l.split())and a[-1]=='NONE'}if f.exists()else set();J={}
for fname in sorted(t.glob('h11Native36_*.log')):
 for l in fname.open():
  a=l.split()
  if a and a[-1]=='NONE':_,i,m=a[0].split('_');J[int(i)]=int(m)
for i in sorted(U):
 if i%mod!=g or i not in X:continue
 for m in X[i]:
  if J.get(i)==m:continue
  tag=f'gcut36_{i}_{m}'
  if tag in done:continue
  r=V[i];q.append((len(X[i]),i,m,[tag+' '+r[0].split(' ',1)[1],*r[1:]]))
q.sort();print('K4-dispersal exact true-status jobs',len(q),flush=True)
with f.open('a')as o:
 for k in range(0,len(q),6):
  z=q[k:k+6];subprocess.run(['/tmp/ico9sixpure/k6GraphNative9',str(cap),'8'],input='\n'.join(H+[str(len(z))]+[s for *_,v in z for s in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=o,stderr=subprocess.DEVNULL,check=True)
