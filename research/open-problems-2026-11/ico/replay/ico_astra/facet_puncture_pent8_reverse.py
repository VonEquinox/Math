"""Independent matching on 30 native chosen circuits, native retained traces only. Separately check previously proposed UNSAT after exact reverse local matching if necessary."""
from facet_puncture_pent8 import O,h,fs
from pathlib import Path
import sys,subprocess
D=h/'puncture10'
def prep():
 ix={int(l.split()[1])for f in D.glob('pent8_bc?.log')for l in f.open()if l.startswith('OPEN')};assert len(ix)==889;T=[list(map(int,l.split()))for j,l in enumerate((O/'p8slack.dat').open())if j>=3 and j-3 in ix];assert len(T)==889
 with(O/'pent8last889.dat').open('w')as f:
  print(1,file=f);print(31,*[sum(1<<i for i in u) for u in fs[1:]],file=f);print(len(T),file=f)
  for r in T:print(*r,file=f)
def go():
 s=(h/'facet_puncture_reverse_flags.cpp').read_text().replace('31','30').replace('for(int u=30;u>=0;u--)','for(int u=29;u>=0;u--)');s=s.replace(' for(int rd=0;',' for(int u:{'+','.join(map(str,fs[0]))+'})for(int i=0;i<30;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);\n for(int rd=0;');s=s.replace('true 30-to-30 regular triangle cap','true 30 distinct original representatives, pentagon cap, other source images completely free');p=O/'pent8_indrev.cpp';e=O/'p8rev';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e,O/'pent8last889.dat','x'],check=True)
if __name__=='__main__':prep();go()
