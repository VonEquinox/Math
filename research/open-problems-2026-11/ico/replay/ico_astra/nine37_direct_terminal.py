from pathlib import Path
import sys,json,os,subprocess
p=Path(__file__).resolve().parent;T=p/'nine_true_top';i,f,cap=map(int,sys.argv[1:]);v=next(z[4:]for z in json.load((T/'run37.json').open())if z[0]==i);v[0]=f'end37_{i}_{f} '+v[0].split(' ',1)[1];H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];
with(T/f'end37_{i}_{f}.log').open('w')as w:subprocess.run(['/tmp/ico9sixpure/k6AmplitudeNative9',str(cap),'8'],input='\n'.join(H+['1',*v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=w,stderr=subprocess.DEVNULL,check=True)
