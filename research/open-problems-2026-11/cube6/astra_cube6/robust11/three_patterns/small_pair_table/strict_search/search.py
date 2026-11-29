from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2
from collections import Counter
import sys,os,subprocess,json,random
p=Path(__file__).resolve().parent;P=p.parents[1];k,r=map(int,sys.argv[1:3]);timeout=float(sys.argv[3]);FN=P/'positive_real_spectrum'/f'strict-k{k}-m{r}.json';assert not FN.exists(),FN;C=[]
def gen(t,i,a):
 if i==6:C.append(tuple(1-u for u in a+(t,)))
 else:
  for v in range(t+1):gen(t-v,i+1,a+(v,))
gen(5,0,())
with TemporaryDirectory()as tmp:
 t=Path(tmp);copy2(p/'reduce.py',t);subprocess.run([sys.executable,'-B',t/'reduce.py',str(k),str(r)],check=True);X=t/f'k{k}m{r}';V=json.loads((X/'jobs.json').read_text());env={**os.environ,'TARGET_K':str(k),'TARGET_M':str(r)};a0=t/'up';b0=t/'lo';up=t/'high';lo=t/'low';RE=random.Random(k);order=[(RE.random()+.08*(v[3]+v[4])+.008*abs(v[6]-5),i)for i,v in enumerate(V)if v[7]==0];order.sort()
 done=0;late=0
 for z,i in order:
  f,a,b,c,e,B,T,h,G=V[i];a0.write_text(f'{X/f} {a} {b} {c} {e} {B} {up}\n');b0.write_text(f'{X/f} {up} {lo}\n')
  try:
   x=subprocess.run(['/tmp/euler-stricthigh-all',a0],env=env,stdout=subprocess.DEVNULL,timeout=timeout);assert x.returncode==0
   x=subprocess.run(['/tmp/euler-strictlow-all',b0],env=env,stdout=subprocess.DEVNULL,timeout=timeout*3);assert x.returncode in(0,7)
  except subprocess.TimeoutExpired:late+=1;continue
  if x.returncode==7:
   vv=next(s for s in lo.read_text().splitlines()if s.startswith('TRUE'));ii=list(map(int,vv.split('original ids')[-1].split()));rr=[(1,C[x])for x in ii];y=[sum(sum(c[j]for j in range(6)if v>>j&1)==d for d,c in rr)for v in range(64)];assert len(rr)==r and y[0]==y[3]==0 and min(y[v]for v in range(1,64)if v!=3)>=k;FN.write_text(json.dumps(dict(k=k,m=r,actual_h=0,planes=rr,hits=y,group=f'h0 unit source full profile {i}'),separators=(',',':')));print('TRUE native strict',k,r,i,dict(sorted(Counter(y[v]for v in range(1,64)if v!=3).items())),flush=True);break
  done+=1
  if done%50==0:print('done',done,'timeout',late,flush=True)
 print('end strict',k,r,'domain',len(order),'NO frames',done,'timeout',late,'upper-only',FN.exists(),flush=True)
