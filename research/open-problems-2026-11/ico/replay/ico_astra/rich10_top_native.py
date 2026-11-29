from pathlib import Path
import os,sys,subprocess,gzip,json
p=Path(__file__).resolve().parent;T=p/'ten_rich10';j,sh,cap,lo,hi=map(int,sys.argv[1:]);Y=json.load(gzip.open(T/'native.gz','rt'));Z=[];H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=T/f'native_ph_1_top{j}.log';skip={q.split()[0]for q in dest.read_text().splitlines()if q.split()and q.strip().endswith(' NONE')}if dest.exists()else set()
for i,h,n,v,w,a in Y:
 if not lo<=n<=hi or i%sh!=j:continue
 for m in a:
  tag=f'r0p1_{i}_{m}';
  if tag not in skip:Z.append((-n,h,i,m,[tag+v[0],*v[1:]]))
Z.sort();
with dest.open('a')as f:
 for k in range(0,len(Z),6):
  u=Z[k:k+6];subprocess.run(['/tmp/ico9sixpure/signVirtualNative10',str(cap),'8'],text=True,input='\n'.join(H+[str(len(u))]+[x for *_,vs in u for x in vs])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
