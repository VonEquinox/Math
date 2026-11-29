"""All newly required true two-level physical endpoint matrices at budget19. Reuse an already certified ordinary result if available; otherwise add necessary joint half-quotas from true private entries. No assumption about actual outer source symmetries."""
from polar_cutgraph_budget import h,budget,generate
from polar_b17_last_joint import run
from concurrent.futures import ThreadPoolExecutor
import sys,os,json
def task(arg):
 k,r=arg
 if (k,r)==(3,16385):return 'previous'
 a=h/'polar_cut_endpoint_drat'/f'{k}_{r}.json';s=h/'polar_cut_endpoint_drat'/f'{k}_{r}.gz'
 if not a.exists():generate(k,r,19,8)
 if s.exists()and json.loads(a.read_text())['code']==20:return 'ordinary'
 tg=f'polar_b19_joint_{k}_{r}'
 if (h/(tg+'.drat.gz')).exists():return 'already-checked'
 run(0,int(sys.argv[2])if len(sys.argv)>2 else 800,False,k,r,tg)
 return 'new'if (h/(tg+'.drat.gz')).exists()else'open'
if __name__=='__main__':
 import contextlib,subprocess
 if sys.argv[1]=='one':
  print(task(tuple(map(int,sys.argv[3:5]))),flush=True)
 else:
  A=[(k,r)for k in(2,3)for r,n,c in budget(k,19,True)[1]]
  def go(a):
   k,r=a
   with (h/f'polar_b19_endpoint_{k}_{r}.log').open('w')as out:q=subprocess.run([sys.executable,__file__,'one',sys.argv[2]if len(sys.argv)>2 else '800',str(k),str(r)],stdout=out,stderr=subprocess.STDOUT)
   print('budget19 physical endpoint',a,'exit',q.returncode,'status', (h/f'polar_b19_endpoint_{k}_{r}.log').read_text().splitlines()[-1],flush=True)
  with ThreadPoolExecutor(max_workers=int(sys.argv[1]))as pool:list(pool.map(go,A))
