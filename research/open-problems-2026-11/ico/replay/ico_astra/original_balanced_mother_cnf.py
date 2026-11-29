"""True original four-section at its sharp fixed-width model values. The cyclic 2-core endpoints and ALL thirty native slack rays are simultaneous columns of the eleven-vertex physical outer. A certified fooling set or exact (joint) SAT may exclude this actual width; a SAT timeout excludes nothing."""
from polar_cutgraph_budget import h,Q,ca
from refined_cnf import encode,O
from itertools import combinations
from pathlib import Path
import json,subprocess,tempfile,sys,gzip,hashlib
def load(w):
 f=h/f'original_balanced_truecore{w}_mother.json';x=json.loads(f.read_text());return [[tuple(map(Q,a))for a in row]for row in x['B']],x['core']
def run(w,cap,mode):
 B,ci=load(w);P=[(i,j)for i,r in enumerate(B)for j,u in enumerate(r)if u!=O];c=[[t for t,(a,b)in enumerate(P[:s])if B[i][b]==O or B[a][j]==O]for s,(i,j)in enumerate(P)];t=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[s,len(k),*k]))for s,k in enumerate(c));p=subprocess.run(['/tmp/ico_orig_core_fool','12','5000000'],input=t,text=True,capture_output=True,check=True);r=p.stdout.split();F=[P[int(i)]for i in r[3:]];assert all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(F,2));print('actual full native mandatory matrix',w,ci,len(B[0]),'incidence fooling',r[:3],F,flush=True)
 if len(F)>=12:print('PASS certificate',flush=True);return
 if mode=='check':return
 if mode=='half':
  import polar_b17_last_joint as hp
  hp.get=lambda n:B;hp.run(1,cap,False,3,1,'original_balanced_augcore'+str(w));return
 with tempfile.TemporaryDirectory(prefix='originalcore')as td:
  c=Path(td)/'c';proof=Path(td)/'p';encode(B,11,c,F,True,True,False);sha=hashlib.sha256(c.read_bytes()).hexdigest();res=subprocess.run([ca,'-q','-t',str(cap),c,proof],capture_output=True);print('result',res.returncode,flush=True)
  if res.returncode==20:
   rr=subprocess.run(['/tmp/ico_drattrim',c,proof],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in rr;(h/f'original_balanced_augcore{w}_plain.gz').write_bytes(gzip.compress(proof.read_bytes(),2));(h/f'original_balanced_augcore{w}_plain.json').write_text(json.dumps(dict(sha=sha,anchor=F))+'\n');print('PASS exact mandatory original core SAT',flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
