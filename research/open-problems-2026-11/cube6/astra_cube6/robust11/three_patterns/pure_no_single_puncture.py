from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;mode=sys.argv[1];h=int(sys.argv[2]);d=11-h;R=25-2*h;low=p.parent.parent/('lower_exact'if mode=='first'else'low_replay');o=p/'zero_single_actual';o.mkdir(exist_ok=True)
for b in map(int,sys.argv[3:]):
 assert 0<=2*b<=R;z=o/f'{mode}-h{h}-b{b}';hi=Path(str(z)+'.log');lo=Path(str(z)+'-low.log')
 with hi.open('w')as f,Path(str(z)+'-step.log').open('w')as g:subprocess.run([str(p/('puncture_first'if mode=='first'else'puncture_ind')),'3','0',str(d),str(b),str(z)],stdout=f,stderr=g,check=True)
 with lo.open('w')as f:subprocess.run([str(low),str(z)+'-lower.in'],stdout=f,check=True)
 L=lo.read_text();print(h,b,R-2*b,'native upper',hi.read_text().splitlines()[-1].split()[-1],L.splitlines()[-1],flush=True)
 if 'SAT 'in L:print('TRUE candidate; decode native',z,flush=True);quit()
