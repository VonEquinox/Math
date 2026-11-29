from itertools import permutations
from pathlib import Path
from subprocess import run
import sys
p=Path(__file__).resolve().parent;w=p/'dual_anchor';w.mkdir(exist_ok=True);mode=sys.argv[1];v=int(sys.argv[2]);ds=list(map(int,sys.argv[3:]));shape=set()
for l in (p.parents[2]/'astra_clifton4'/'real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());shape.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(shape)==243
V=[s for s in range(128)if s.bit_count() in(1,2,3)];wt={s:(0,10,2,1)[s.bit_count()]for s in V};rep=[]
for d,a in sorted(shape):
 H=lambda s,b:sum(b[j]for j in range(7)if s>>j&1)==d;loss=60-sum(wt[s]for s in V if H(s,a));assert loss==0 or loss>=12
 if loss<=0 or loss>21:continue
 # Stabilizer is full Sn on each side of weak small side v (assumed first labels)
 idx=list(range(v.bit_count()));jdx=list(range(v.bit_count(),7));rr={tuple(sorted(b[j]for j in idx)+sorted(b[j]for j in jdx))for b in set(permutations(a))}
 for b in sorted(rr):rep.append((loss,d,b))
rep.sort();low=p.parent.parent/('lower_exact'if mode=='first'else'low_replay')
for dd in ds:
 budget=3+dd*wt[v];assert budget<22 # excludes two nonunits; and LS shift for two positive singl not implemented.
 test=[(0,0,None)]+[h for h in rep if h[0]<=budget];print('mode',mode,'v',v,'def',dd,'total raw budget',budget,'fixed candidates',len(test),flush=True)
 for ti,(loss,d,vec) in enumerate(test):
  if ti==0:continue
  res=budget-loss;assert res<20
  for single in ([0]if res<10 else[1,1<<v.bit_count(),0]):
   assert not(single and d) # all our requested budgets <22; one nonunit and one positive not jointly possible
   for B in range((res-10*bool(single))//2+1):
    f=w/f'{mode}-v{v}-d{dd}-t{ti}-p{single}-b{B}';hi=open(str(f)+'.log','w');err=open(str(f)+'-progress.log','w');args=[str(p/('puncture_first'if mode=='first'else'puncture_ind')),str(v),str(single),str(dd),str(B),str(f)]
    if d:args+=list(map(str,(d,*vec)))
    run(args,stdout=hi,stderr=err,check=True);hi.close();err.close();o=open(str(f)+'-low.log','w');run([str(low),str(f)+'-lower.in'],stdout=o,check=True);o.close();ll=Path(str(f)+'-low.log').read_text();last=ll.splitlines()[-1];print('BRANCH',dd,v,ti,loss,single,B,Path(str(f)+'.log').read_text().split()[-1],last,flush=True)
    if 'SAT 'in ll:print('NATIVE CANDIDATE TO DECODE',f,args,flush=True);quit()
 print('FINISHED',dd,v,'in',len(test),'fixed-face classes',flush=True)
