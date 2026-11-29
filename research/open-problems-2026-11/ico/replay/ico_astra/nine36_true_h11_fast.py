"""Early extra exact-status native geometry for N36, covering first the estimated h=11 cases where all eleven triangles must truly fail. Use previous exact sheet equality only as a safe skip; do not reject on a cutoff. These checks are independent of the standard block partition pending generation."""
from nine_seven_physical import mk
from pathlib import Path
from collections import Counter
import sys,json,subprocess,os
p=Path(__file__).resolve().parent;T=p/'nine_true_top';G=p/'nine_eight'
def run(j,sh,cap):
 R={int(a[0]):a for l in(p/'nine_allpure/byN/n36.dat').open()if(a:=l.split())};pre={};rr={int(a[0]):sum(z=='0'for z in a[4:])for l in(p/'nine_nondouble/charts.dat').open()if(a:=l.split())}
 for k in (0,1):
  op=set(json.load((G/f'pending38_e{k}.json').open()));pre.update({tuple(a[1:]):int(a[0])not in op for l in(G/f'type{k}.dat').open()if(a:=l.split())})
 U={i for i,a in R.items()if int(a[6])==11 and rr[int(a[1])]>=8 and i%sh==j and not pre.get(tuple(a[1:]),False)};sf=T/'status36.json'
 if sf.exists():U&={int(i)for i,s in json.load(sf.open()).items()if not s}
 Z={int(R[i][1])for i in U};rk={i:list(map(int,l.split()[2:]))for i,l in enumerate((p/'nine_one_opp/rankcharts.dat').open())if i in Z};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=T/f'h11Native36_{j}.log';known={l.split()[0]for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set()
 with dest.open('a')as f:
  batch=[]
  for i in sorted(U):
   if f'sn36_{i}_2047'in known:continue
   k,reason,W=mk(' '.join(R[i]),rk,36);assert k==i
   if not W:continue
   assert len(W)==1 and W[0][1]==2047;v=W[0][4:];v[0]=f'sn36_{i}_2047 '+v[0].split(' ',1)[1];batch.append(v)
   if len(batch)>=10:
    subprocess.run(['/tmp/ico9sixpure/k6AmplitudeNative9',str(cap),'8'],input='\n'.join(H+[str(len(batch))]+[y for z in batch for y in z])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True);batch=[]
  if batch:subprocess.run(['/tmp/ico9sixpure/k6AmplitudeNative9',str(cap),'8'],input='\n'.join(H+[str(len(batch))]+[y for z in batch for y in z])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
def cert():
 d=set()
 for f in T.glob('h11Native36_*.log'):
  for l in f.open():
   a=l.split()
   if a and a[-1]=='NONE':
    tag,i,w=a[0].split('_');assert tag=='sn36'and w=='2047';d.add(int(i))
 return d
if __name__=='__main__':run(*map(int,sys.argv[1:]))
