from pathlib import Path
import sys,json,gzip,os,subprocess
D=Path(__file__).resolve().parent/'ten_rich10';n,sh,m0,cap=map(int,sys.argv[1:]);M={int(a[0]):int(a[1])for l in(D/'starExplicitMaps.dat').open()if(a:=l.split())and int(a[3])==n};good=set()
for f in D.glob('actual_starRep*.log'):
 for l in f.open():
  q=l.split()
  if q and q[0]=='finished'and q[-1]=='NONE':good.add(int(q[1]))
Z={i for i,r in M.items()if r not in good and i%m0==sh};V=json.load(gzip.open(D/'native.gz','rt'));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];jobs=[]
for i,h,N,v,w,ac in V:
 if i in Z:
  for f in ac:jobs.append((len(ac),i,f,[f'r0p1_{i}_{f}'+v[0],*v[1:]]))
jobs.sort();print('physical N',n,'source',len(Z),'jobs',len(jobs),flush=True)
with(D/f'native_ph_1_fastN{n}_{sh}.log').open('a')as out:
 for i in range(0,len(jobs),10):
  Q=jobs[i:i+10];subprocess.run(['/tmp/ico9sixpure/k6GraphNative10',str(cap),'8'],input='\n'.join(H+[str(len(Q))]+[a for *_,v in Q for a in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=out,stderr=subprocess.DEVNULL,check=True)
