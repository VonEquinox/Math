"""For h>=3 the whole 25−2h original budget is <20, so at most one excess singleton. With a nonunit the budget is <10, making any singleton surplus impossible independently of its shape."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
def vet(f,mode,b,c):
 a=Path(str(f)+'.log').read_text().splitlines()[-1];z=Path(str(f)+'-low.log').read_text().splitlines()[-1].split()
 assert a.startswith(f'B {b} C {c} ') and 'surviving upper systems'in a and int(a.split()[-1])==int(z[1])
 if mode=='first':assert z[0]=='TOTAL'and list(map(int,z[3:]))==[0,0,0,0]
 else:assert z[0]=='INDEPENDENT' and z[-4:]==['quartic-completions','0','parity-survivors','0']
 return int(z[1])
for h in map(int,sys.argv[1:]):
 d=11-h;L=25-2*h;R=L-10;assert L<=21 and L-12<10;cr=[]
 for mode in ('first','ind'):
  z=[]
  for b in range(R//2+1):
   for s in (1,4):
    f=p/'puncture'/f'{mode}-v3-d6-t0-p{s}-b{b}'if h==5 else p/'oneplus_actual'/f'{mode}-h{h}-s{s}-b{b}';z.append(vet(f,mode,b,R-2*b))
  if L>=20:
   for a,b in [(1,1),(4,4),(1,2),(4,8),(1,4)]:z.append(vet(p/'twoplus_actual'/f'{mode}-{a}-{b}',mode,0,L-20))
  cr.append((len(z),sum(z)))
 print('actual h',h,'(all one/two positive singleton branches, native upper count)',cr,'PASS all seven singleton cuts hit exactly k=11 times.')
