from pathlib import Path
import os,subprocess,sys,json
from nine36_joint_status_ledger import collect
p=Path(__file__).resolve().parent;t=p/'nine_true_top';sh,mo,lim=map(int,sys.argv[1:]);J=set(json.load((t/'pending36_final.json').open()));valid,closed=collect();Y={i:r for i,h,n,k,*r in json.load((t/'run36.json').open())};base=Path('/tmp/ico_gall30.dat').read_text().splitlines();base=base[:3+int(base[2])];out=t/f'all6cut_n36_{sh}_{mo}_{lim}.log';prior=set()
for f in t.glob('all6cut_n36*.log'):
 for l in f.open():
  q=l.split()
  if q and q[-1]=='NONE':prior.add(q[0])
Q=[]
for i in sorted(J-closed):
 if i%mo!=sh:continue
 for m in valid.get(i,[]):
  tag=f'sixnodes_{i}_{m}'
  if tag not in prior:Q.append((len(valid[i]),i,[tag+' '+Y[i][0].split(' ',1)[1],*Y[i][1:]]))
Q.sort();print('all six native nodes physically required; existing live exact-status jobs',len(Q),flush=True)
with out.open('a')as f:
 for j in range(0,len(Q),3):
  q=Q[j:j+3];subprocess.run(['/tmp/ico9sixpure/k6All6CutNative9',str(lim),'8'],input='\n'.join(base+[str(len(q))]+[v for l,i,x in q for v in x])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
