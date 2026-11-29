from refined_cnf import *
from collections import Counter
from itertools import combinations
import subprocess,sys,json
def run(file,cap=20000):
 X=json.loads(file.read_text());Y=X['positive'];S=load(False);E=[(i,j)for i in range(32)for j in range(30)if S[i][j]!=O];D=[sum(1<<k for k,(r,c)in enumerate(Y)if r>>i&c>>j&1)for i,j in E];a=[[k for k in range(j)if not(D[k]&v)]for j,v in enumerate(D)];s='840\n'+'\n'.join(' '.join(map(str,[i,len(x),*x]))for i,x in enumerate(a));r=subprocess.run(['/tmp/ico_gfool','12',str(cap)],input=s,text=True,capture_output=True,check=True).stdout.strip().split();out=[E[int(i)]for i in r[3:]];print(file.stem,*r[:3],flush=True);return out
if __name__=='__main__':
 for f in sorted(here.glob('partial_gamma_cones_*_1.json')):
  p=f.with_name(f.stem.replace('cones_','fool_')+'.json');o=run(f);p.write_text(json.dumps(o)+'\n')
