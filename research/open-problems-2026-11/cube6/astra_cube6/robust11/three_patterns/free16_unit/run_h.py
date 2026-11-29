from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement as cw
import os,subprocess,json,sys,tempfile,hashlib,shutil
p=Path(__file__).resolve().parent;k,r=map(int,sys.argv[1:3]);phase=int(sys.argv[3])if len(sys.argv)>3 else -1;X=p/f'k{k}m{r}';Z=json.loads((X/'jobs.json').read_text());env=dict(os.environ,TARGET_K=str(k),TARGET_M=str(r));C=[]
def gen(z,i,x):
 if i==6:C.append(tuple(1-b for b in x+(z,)));return
 for b in range(z+1):gen(z-b,i+1,x+(b,))
gen(5,0,());assert len(C)==462
for i,(cf,a,b,c,e,B,T,h,G)in sorted(enumerate(Z),key=lambda z:(z[1][1]+z[1][2]+z[1][3],z[1][4],z[0])):
 if h!=phase:continue
 if False:continue
 out=X/f'{i}.log';pf=X/'YES.json'
 if pf.exists():break
 if out.exists():continue
 with tempfile.TemporaryDirectory(dir=X,prefix='jobwork-')as tmp:
  d=Path(tmp);inp=d/'HIGH';lo=d/'LOW';ju=d/'up.jobs';jl=d/'lo.jobs';ju.write_text(f'{X/cf} {a} {b} {c} {e} {B} {inp}\n');jl.write_text(f'{X/cf} {inp} {lo}\n')
  subprocess.run([p.parents[2]/'pair_small_exact/bin/high',ju],env=env,check=True,stdout=subprocess.DEVNULL);res=subprocess.run([p.parents[2]/'pair_small_exact/bin/low',jl],env=env,stdout=subprocess.DEVNULL)
  if res.returncode==7:
   line=next(x for x in lo.read_text().splitlines()if x.startswith('TRUE'));ids=list(map(int,line.split('original ids')[-1].split()));cc=[C[j]for j in ids];y=[sum(sum(c[j]for j in range(6)if s>>j&1)==1 for c in cc)for s in range(64)];assert len(cc)==r and y[0]==0 and y[3]==h and min(y[s]for s in range(1,64)if s!=3)>=k;pf.write_text(json.dumps(dict(k=k,m=r,rows=cc,hits=y,actual_h=h,case=i),separators=(',',':')));print('NATIVE YES',k,r,h,i,flush=True);break
  assert res.returncode==0
  z=lo.read_text();hh=inp.open().readline().strip();assert z.strip().endswith('native systems zero');q=z.splitlines();header=list(map(int,hh.split()));assert len(q)==header[-1]+1;out.write_text(f'{i} {hh}\n{q[-1]}\n'+hashlib.sha256(z.encode()).hexdigest()+'\n')
  print('ok',k,i,cf,hh,q[-1],flush=True)
