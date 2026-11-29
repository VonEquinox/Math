from polar_cutgraph_budget import h,budget,generate
from polar_b17_last_joint import run
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,subprocess,json
def old(k,r):
 for f in [*(h.glob(f'polar_b*joint_{k}_{r}.drat.gz')),h/'polar_cut_endpoint_drat'/f'{k}_{r}.gz']:
  if f.exists():return f.name
 return None
def one(k,r,cap):
 p=old(k,r)
 if p:print('prior exact',p);return
 if not(h/'polar_cut_endpoint_drat'/f'{k}_{r}.json').exists():generate(k,r,20,10)
 p=old(k,r)
 if p:print('ordinary exact',p);return
 tg=f'polar_b20_joint_{k}_{r}';run(0,cap,False,k,r,tg);print('RESULT',k,r,old(k,r)or'OPEN',flush=True)
def main():
 args=[(k,r)for k in(2,3)for r,orb,c in budget(k,20,True)[1]];print('physical two-level endpoint residual budget20:',len(args),'already exact',sum(bool(old(k,r)) for k,r in args),flush=True)
 def task(q):
  k,r=q
  if old(k,r):return
  with(h/f'polar_b20_two_{k}_{r}.log').open('w')as f:subprocess.run([sys.executable,__file__,'one',str(k),str(r),'650'],stdout=f,stderr=subprocess.STDOUT)
  print('two-level physical endpoint',k,r,old(k,r)or'OPEN',flush=True)
 with ThreadPoolExecutor(max_workers=3)as P:list(P.map(task,args))
if __name__=='__main__':
 if len(sys.argv)>=2 and sys.argv[1]=='one':one(*map(int,sys.argv[2:]))
 else:main()
