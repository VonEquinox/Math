"""Reverse ALL-root/all-facet exact arc-consistency plus local perfect matching on all genuine survivor omissions. Recompute the 31 retained physical facet traces at every branch from actual 30 selected circuits. The other 2–4 source circuits are unconstrained; no positivity beyond the genuine six protected triangles is imposed."""
from pathlib import Path
import subprocess,sys,time
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from reflection_search import fs
D=h/'puncture10';O=Path('/tmp/ico_punc9')
def run(k):
 p=D/f'pent9root{k}.log'
 while 'PASS' not in p.read_text():time.sleep(2)
 L=[tuple(map(int,l.split()[1:])) for l in p.read_text().splitlines()if l.startswith('OPEN ')]
 A={}
 for l in (O/'pent9iso.dat').open():
  q=list(map(int,l.split()));A[q[0]]=q[3:]
 fp=O/f'p9revsi{k}.dat';n=len(L)
 with fp.open('w')as out:
  print(1,file=out);print(31,*[sum(1<<x for x in t)for t in fs[1:]],file=out);print(n,file=out)
  for j,(s,m)in enumerate(L):
   C=[x for i,x in enumerate(A[s])if not(m>>i&1)];assert len(C)==30 and sum(x.bit_count()==3 for x in C)==6
   print(j,*C,file=out)
 s=(h/'facet_puncture_reverse_flags.cpp').read_text().replace('31','30').replace('for(int u=30;u>=0;u--)','for(int u=29;u>=0;u--)')
 s=s.replace(' for(int rd=0;',' for(int u:{'+','.join(map(str,fs[0]))+'})for(int i=0;i<30;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);\n for(int rd=0;').replace('true 30-to-30 regular triangle cap','above pentagon-punctured true 31-facet traces and six forced genuine off-pentagon triangles')
 cpp=O/f'p9remaining{k}.cpp';exe=O/f'p9remaining{k}';cpp.write_text(s);subprocess.run(['g++','-O3','-std=c++17',cpp,'-o',exe],check=True)
 proc=subprocess.Popen([exe,fp,'x'],stdout=subprocess.PIPE,text=True)
 for line in proc.stdout:
  if line.startswith('OPEN'):
   a,j,z=line.split();j=int(j);print('OPEN',*L[j],flush=True)
  else:print(line,end='',flush=True)
 assert proc.wait()==0
if __name__=='__main__':run(int(sys.argv[1]))
