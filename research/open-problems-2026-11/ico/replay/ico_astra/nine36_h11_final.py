from pathlib import Path
import json,os,subprocess,sys
p=Path(__file__).resolve().parent;d=p/'nine_true_top';U=set(json.load((d/'pending36_final.json').open()));R={int(q[0]):int(q[6])for l in(p/'nine_allpure/byN/n36.dat').open()if(q:=l.split())};V={i:v for i,_,n,ng,*v in json.load((d/'run36.json').open())};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];sh,nd,cap=map(int,sys.argv[1:]);q=[]
for i in sorted(U):
 if R[i]!=11 or i%nd!=sh:continue
 v=V[i];q.append([f'gcut36_{i}_2047 '+v[0].split(' ',1)[1],*v[1:]])
with(d/f'gcut36_endA{sh}.log').open('a')as dst:
 for i in range(0,len(q),2):
  a=q[i:i+2];subprocess.run(['/tmp/ico9sixpure/k6GraphNative9',str(cap),'8'],input='\n'.join(H+[str(len(a))]+[s for v in a for s in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=dst,stderr=subprocess.DEVNULL,check=True)
print('total attempts',len(q),flush=True)
