from pathlib import Path
import sys,os,json,subprocess
p=Path(__file__).resolve().parent;T=p/'nine_true_top';d=p/'ten_nine';n=int(sys.argv[1])if len(sys.argv)>1 else 37;cap=int(sys.argv[2])if len(sys.argv)>2 else 4500;x=json.load((T/f'run{n}.json').open());H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];todo={i:q for i,q in ((222,[4091]),(4514,[2047]))}if n==38 else{int(i):q for i,q in json.load((T/'fused_status37.json').open()).items()};seen=set();jobs=[]
for i,m,k,g,*v in x:
 if i in seen or i not in todo:continue
 seen.add(i)
 for f in todo[i][:2]:jobs.append((i,f,[f'sns{n}_{i}_{f} '+v[0].split(' ',1)[1],*v[1:]]))
with(d/f'k6Signs{n}.log').open('w')as f,(d/f'k6Signs{n}.trace').open('w')as g:
 for j in range(0,len(jobs),4):
  b=jobs[j:j+4];subprocess.run(['/tmp/ico9sixpure/k6JointSignNative9',str(cap),'8'],input='\n'.join(H+[str(len(b))]+[w for _,_,v in b for w in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=g,check=True)
