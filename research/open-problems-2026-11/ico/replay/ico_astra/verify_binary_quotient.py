'''Assert complete verdicts against independent rank-2/rank-3 signed quotient catalogs; false, unsupported or missing CSP verdicts cannot pass.'''
from pathlib import Path
from itertools import combinations
from math import prod
from collections import Counter
from verify_low6_types import run
from verify_graphic6_types import go as graphic
from gale_ranktwo_threelines import gen
root=Path(__file__).parent

def keys(src):
 t=Path(src).read_text().splitlines();h=3+int(t[2]);i=h+1;D={}
 while i<len(t):
  q=t[i].split();N=int(q[1]);assert q[0]not in D;D[q[0]]=N;i+=1+int(q[2+N]);
 return D

def check(n,D,files):
 seen=set();
 for p in files:
  path=root/p
  if not path.is_file():continue
  for l in path.read_text().splitlines():
   a=l.split()
   if len(a)<7 or a[0]not in D:continue
   assert a[1]=='n,circuits'and int(a[2])==n and int(a[3])==D[a[0]] and a[-1]!='FOUND'
   if a[-1]=='NONE':seen.add(a[0]);
 assert seen==set(D),(n,sorted(set(D)-seen));return len(D)
if __name__=='__main__':
 run();graphic()
 for n in(30,32):
  gen(n);s5=check(n,keys(f'/tmp/ico_threel{n}.dat'),[f'gale_frame5_{n}.log']);s6=check(n,keys(f'/tmp/ico_fourl{n}.dat'),[f'gale_low6_{n}.log',f'gale_trade6_{n}.log',f'gale_mod6_{n}.log',f'gale_mod6_big{n}.log',f'gale_fiber6_big{n}.log']);g6=check(n,keys(f'/tmp/ico_graph6_{n}.dat'),[f'gale_graphic6_{n}.log']);print('VERIFIED binary-quotient exclusion, target',n,'number of keyed infeasible dictionaries by ranks 2 / rank-3 <=4 lines / rank-3 5-6 graphic lines:',s5,s6,g6,flush=True)
 for nm in('gale_fiber5_control.log','gale_fiber6_control.log','gale_frame5_control.log','gale_graphic6_control.log'):
  L=[r for r in (root/nm).read_text().splitlines()if ' n,circuits 'in r];assert L and all(r.endswith(' FOUND')for r in L)
 print('Genuine positive controls passed')
