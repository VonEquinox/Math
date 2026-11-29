from pathlib import Path
import json,sys
h=Path(__file__).resolve().parent;O=h/'pent10_fivefour'
def prep():
 from itertools import combinations
 from fractions import Fraction
 sys.path.insert(0,str(h.parent/'ico_mining'));from reflection_search import G
 W={4,5,10,12,13,15,18,21,22,25};gg=[a[32:]for a in G if a[0]==0];L=[tuple(map(int,l.split()))for l in(O/'mass/n6.dat').open()];a={};ind={}
 for i,x in enumerate(L):
  if len(W&set(x))in(0,5,6):
   ind[i]=x
   for g in gg:a[tuple(sorted(g[z]for z in x))]=x
 rem=set(ind.values());assert len(rem)==937
 for d in ('gamma_pentline','gamma_pentsup','gamma_cover','gamma_protected6','gamma_game','numeric'):
  for p in (O/d).glob('*.json'):
   if p.stem.startswith(('joint_','binary_')):continue
   x=tuple(map(int,p.stem.split('_')));can=[a[t]for t in combinations(x,6)if t in a]
   if not any(t in rem for t in can):continue
   if Fraction(json.loads(p.read_text())['q'])>10:rem.difference_update(can)
 for f in(O/'mass').glob('result_n6_*of*.log'):
  for l in f.open():
   t=l.split()
   if t[0]=='COVER'and int(t[1])in ind:rem.discard(ind[int(t[1])])
 records=sorted(rem,key=lambda d:(len(set(d)&W),d),reverse=True)
 (O/'mass/extreme_todo.dat').write_text(''.join(str(len(set(d)&W))+' '+' '.join(map(str,d))+'\n'for d in records));print('frozen unreplayed only raw actual extremes',len(records),flush=True)

def run(j,n,N):
 from pent10_gamma_puncture import cert
 P=O/'gamma_protected6';ct=0
 for k,l in enumerate((O/'mass/extreme_todo.dat').open()):
  if k%n!=j:continue
  z,*d=map(int,l.split());d=tuple(d);p=P/('_'.join(map(str,d))+'.json')
  if p.exists():continue
  q=cert(d,p);print('TARGET',z,d,q,'BOUND'if q>10 else'WEAK',flush=True);ct+=1
  if ct>=N:break
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:run(*map(int,sys.argv[1:]))
