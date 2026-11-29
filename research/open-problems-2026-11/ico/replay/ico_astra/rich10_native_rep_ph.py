from pathlib import Path
from collections import Counter
import json,gzip,sys,os,subprocess
p=Path(__file__).resolve().parent/'ten_rich10';sh,nd,n0,cap=map(int,sys.argv[1:]);G={int(i):v for i,v in json.load((p/f'verifiedNative{n0}.json').open()).items()};U={q[0]for q in G.values()};prior=set()
for f in p.glob('native_ph_*.log'):
 for l in f.open():
  a=l.split()
  if a and a[-1]=='NONE'and int(a[3])==n0:_,i,m=map(int,a[0][3:].split('_'));prior.add((i,m))
X=json.load(gzip.open(p/'native.gz','rt'));Z=[];H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];
for i,h,n,v,w,e in X:
 if i not in U or i%nd!=sh:continue
 for m in e:
  if(i,m)not in prior:Z.append((i,m,[f'r0p1_{i}_{m}'+v[0],*v[1:]]))
with(p/f'native_ph_1_fullRepN{n0}_{sh}.log').open('a')as f:
 for k in range(0,len(Z),5):
  rows=Z[k:k+5];subprocess.run(['/tmp/ico9sixpure/signVirtualNative10',str(cap),'8'],text=True,input='\n'.join(H+[str(len(rows))]+[u for _,_,v in rows for u in v])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
