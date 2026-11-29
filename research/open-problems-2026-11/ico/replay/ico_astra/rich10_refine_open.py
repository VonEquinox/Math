from pathlib import Path
import json,gzip,subprocess,os,sys
p=Path(__file__).resolve().parent/'ten_rich10';n0=int(sys.argv[1]);sh=int(sys.argv[2]);j=int(sys.argv[3]);lim=int(sys.argv[4]);D={};
for f in p.glob('native_ph_*.log'):
 for l in f.open():
  t=l.split()
  if not t or t[-1]not in('NONE','OPEN','FOUND')or int(t[3])!=n0:continue
  k,i,m=map(int,t[0][3:].split('_'));D[i,m]=D.get((i,m),False)or t[-1]=='NONE'
sel={(i,m)for(i,m),a in D.items()if not a and i%sh==j};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];Y=json.load(gzip.open(p/'native.gz','rt'));q=[]
for i,h,n,v,w,E in Y:
 if n!=n0:continue
 for m in E:
  if(i,m)in sel:q.append([f'r0p1_{i}_{m}'+v[0],*v[1:]])
with(p/f'native_ph_1_k6Ref{n0}_{j}.log').open('a')as f:
 for a in range(0,len(q),4):
  g=q[a:a+4];subprocess.run(['/tmp/ico9sixpure/k6AmplitudeNative10',str(lim),'8'],text=True,input='\n'.join(H+[str(len(g))]+[x for v in g for x in v])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
print('attempted',len(q),flush=True)
