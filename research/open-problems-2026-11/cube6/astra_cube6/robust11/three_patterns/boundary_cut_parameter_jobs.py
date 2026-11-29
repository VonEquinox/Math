from pathlib import Path
from itertools import product
import subprocess,sys,time,os,hashlib
p=Path(__file__).resolve().parent;gcut=int(sys.argv[1]);o=p/f'g{gcut}boundary';o.mkdir(exist_ok=True);J=[]
when=lambda x:x[9]>13
for h in (5,4,3,2):
 for a,b,c,d,e in product(range(6),range(8),range(8),range(12),range(12)):
  f=23-4*a-3*b-3*c-2*d-2*e;g=27-sum((a,b,c,d,e,f));B=27-h-6*a-2*b-7*c-4*e;C=25-2*h-2*B
  if min(f,B,C)<0 or g!=gcut:continue
  base=f'h{h}-{a}{b}{c}{d}{e}';J.append((base,h,a,b,c,d,e,f,B,C))
for base,h,a,b,c,d,e,f,B,C in sorted(J,key=lambda x:(when(x),-x[1],x[2]+x[3]+x[4],x[6])):
 q=o/(base+'.in');reuse=list((p/'h5boundary').glob((f'b{B}-a{a}'+(f'w{b}'if b else '')+f'c{c}e{e}.in')))if h==5 else[]
 if reuse:
  if q.exists():assert q.read_bytes()==reuse[0].read_bytes()
  else:q.symlink_to(reuse[0])
 else:
  with (o/(base+'-prep.log')).open('w')as f0:subprocess.run([str(p/'pair_boundary_general_prep'),*map(str,(h,a,b,c,e,B)),str(q)],stdout=f0,check=True)
 # Stronger prior unrestricted lower replay may be shared when the complete original high source agrees.
 le=o/(base+'-complete.log')
 if reuse:
  cq=reuse[0].with_name(reuse[0].stem+'-complete.log')
  if cq.exists()and cq.read_text().splitlines() and cq.read_text().splitlines()[-1].startswith('COMPLETE '):
   if not le.exists():le.symlink_to(cq)
   print('shared genuine unconstrained proof',base,flush=True);continue
 with le.open('w')as f0:r=subprocess.run([str(p/'pair_boundary_unrestricted_low_extend'),str(q),'0',q.open().readline().split()[-1]],stdout=f0)
 print(base,'unrestricted',r.returncode,le.read_text().splitlines()[-1:],flush=True)
 if r.returncode:exit(r.returncode)
(o/'jobs.txt').write_text('\n'.join(' '.join(map(str,l))for l in J)+'\n')
