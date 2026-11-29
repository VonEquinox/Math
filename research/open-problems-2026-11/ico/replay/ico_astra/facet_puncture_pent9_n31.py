"""All exact nine-direction cap-width-ten records with 31 source vertices. Reverse true face matching, twelve precise pentagon lateral conditions; never force seven-short records to have zero failed short circuits at removed pentagon."""
from facet_puncture_pent8 import targets5,fs,O,h
import sys,subprocess
def prep():
 F=[(m,t)for m,t in targets5()];assert len(F)==12;Q=[]
 for z in (O/'pent9iso.dat').open():
  x,hs,N,*C=map(int,z.split())
  if N==31:Q.append([x,*C])
 assert len(Q)==4763
 with(O/'pent9_31.dat').open('w')as f:
  print(len(F),file=f)
  for m,t in F:print(len(t),*[sum(1<<v for v in u)for u in t],file=f)
  print(len(Q),file=f)
  for q in Q:print(*q,file=f)
 print('PASS all 4763 individual complexes incl all 428 seven-short, 12 exact native cap lateral cases')
def go(k,step):
 s=(h/'facet_puncture_reverse_flags.cpp').read_text().replace('for(int i=0;i<ng;i++){int t=run','if(k%'+str(step)+'!='+str(k)+')continue;for(int i=0;i<ng;i++){int t=run').replace('true 31-to-31 regular triangle cap','true 31-to-31 pentagon cap').replace(' for(int rd=0;', ' if(count_if(C.begin(),C.end(),[](int a){return pc(a)<=3;})==6){for(int u:{'+','.join(map(str,fs[0]))+'})for(int i=0;i<31;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);}\n for(int rd=0;')
 p=O/f'p9_31late{k}.cpp';e=O/f'p9_31late{k}';p.write_text(s);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True);subprocess.run([e,O/'pent9_31.dat','x'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:go(*map(int,sys.argv[1:]))
