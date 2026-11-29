import json,subprocess,os,sys
from pathlib import Path
T=Path(__file__).resolve().parent/'nine_true_top';q=json.load((T/'activeModel36h13.json').open());r=json.load((T/'run36.json').open());V={i:v for i,_,_,_,*v in r};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];i=int(sys.argv[1]);lim=int(sys.argv[2]);j=q['jobs'][str(i)]['8191'];v=V[i];X=['gm36_'+str(i)+'_8191 '+v[0].split(' ',1)[1],*v[1:],*q['model'][j].splitlines()];f=T/f'gm36_full13_{i}_{lim}.log'
with f.open('w')as z,(f.with_suffix('.trace')).open('w')as err:subprocess.run(['/tmp/ico9sixpure/k6GaleOne9',str(lim),'8'],input='\n'.join(H+['1']+X)+'\n',env=dict(os.environ,ICO_MINFAILED='11'),text=True,stdout=z,stderr=err,check=True)
