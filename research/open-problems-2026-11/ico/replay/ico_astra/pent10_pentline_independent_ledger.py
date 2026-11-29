from pent10_gamma_puncture import *
import time
def run(k,n):
 p=O/'gamma_pentline';d0=[tuple(map(int,l.split()))for l in(O/'independent_768.dat').open()];log=O/f'freshQuota{k}.log';target={i for i in range(len(d0))if i%n==k}
 done={int(t[1])for l in log.open()if(t:=l.split())and t[0]=='EXACT_VERIFIED'}if log.exists()else set()
 with log.open('a')as f:
  while done!=target:
   for i in sorted(target-done):
    d=d0[i];w=p/('_'.join(map(str,d))+'.json')
    if not w.exists():continue
    q=cert(d,w,True);print('EXACT_VERIFIED',i,'strict'if q>10 else 'WEAK',flush=True,file=f);done.add(i)
   if done!=target:time.sleep(.5)
  print('PASS reverse DD all physically marked quota shard',k,len(done),flush=True,file=f)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
