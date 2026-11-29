from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;mode=sys.argv[1];low=p.parent.parent/('lower_exact'if mode=='first'else'low_replay');out=p/'oneplus_actual';out.mkdir(exist_ok=True)
for h in map(int,sys.argv[2:]):
 d=11-h;rr=3+2*d-10;assert rr>=0
 for b in reversed(range(rr//2+1)):
  for s in (1,4):
   r=out/f'{mode}-h{h}-s{s}-b{b}';hi=Path(str(r)+'.log');lo=Path(str(r)+'-low.log')
   with hi.open('w')as o,Path(str(r)+'-progress.log').open('w')as g:subprocess.run([str(p/('puncture_first'if mode=='first'else'puncture_ind')),'3',str(s),str(d),str(b),str(r)],stdout=o,stderr=g,check=True)
   with lo.open('w')as o:subprocess.run([str(low),str(r)+'-lower.in'],stdout=o,check=True)
   H=hi.read_text().splitlines()[-1];L=lo.read_text();print(h,s,b,rr-2*b,'raw',H.split()[-1],L.splitlines()[-1],flush=True)
   if 'SAT 'in L:print('TRUE candidate inspect',r,flush=True);quit()
 print('COMPLETE one surplus singleton of either orbit, pure original units, actual q hits',h,flush=True)
