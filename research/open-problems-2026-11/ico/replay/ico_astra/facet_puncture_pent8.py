"""Pentagonal row deletion, eight original-shore transverse directions. Input all 25,457 signed outputs from full rank-three atlas, exact circuit-complex isomorphism quotient; process N=31/32/33. Only six-short records spend all six short circuits on obligatory non-incident original vertices; seven-short records are NOT forced to do so. Extra circuits may project anywhere in W, never assumed merely interior."""
from facet_puncture_n31_face import *
from itertools import combinations
from collections import Counter
import subprocess,tempfile,sys
O=Path('/tmp/ico_punc9')
def targets5():
 F=set(fs[0]);ne=[i for i in range(1,32)if len(F&set(fs[i]))==2];assert len(F)==len(ne)==5
 for m in range(32):
  X={ne[i]for i in range(5)if m>>i&1};k=len(X)
  if k>2 and k!=5 or k==2 and not set.intersection(F,*[set(fs[i])for i in X]):continue
  T=[]
  for i in range(1,32):
   T.append(set(fs[i])|({30}if i in X else set()))
   if i in ne and i not in X:T.append((F&set(fs[i]))|{30})
  yield m,T
def pre():
 A=[list(map(int,l.split()))for l in(O/'pent8red.dat').open()];assert len(A)==571;Q=[(x,C)for x,h,N,*C in A if N==31];F=[(m,t)for m,t in targets5()];assert len(F)==12 and len(Q)==272
 fr=[str(len(F)),*[' '.join(map(str,[len(t),*(sum(1<<v for v in u)for u in t)]))for m,t in F],str(len(Q)),*[' '.join(map(str,[x,*C]))for x,C in Q]];(O/'pent8_31.dat').write_text('\n'.join(fr)+'\n');face=[sum(1<<z for z in v)for v in fs[1:]];cnt=sum(sum(1 for r in combinations(range(N-6),N-30))for x,h,N,*C in A if h==6 and N>31)
 with(O/'p8slack.dat').open('w')as f,(O/'p8slackmeta.dat').open('w')as meta:
  print(1,file=f);print(len(face),*face,file=f);print(cnt,file=f);idx=0
  for x,h,N,*C in A:
   if N==31:continue
   assert h==6 and N in(32,33)
   for r in combinations([i for i,c in enumerate(C)if c.bit_count()==4],N-30):
    print(idx,*[c for i,c in enumerate(C)if i not in r],file=f);print(idx,x,*r,file=meta);idx+=1
  assert idx==cnt
 print('PASS pentagonal 8dir: 272 exact31 dictionaries all 12 genuine lateral strata; 299 larger dictionaries positive short count=6, total marked native 30 possible full four-slot omissions:',cnt,flush=True)
def n31(k,step):
 s=(h/'facet_puncture_reverse_flags.cpp').read_text();s=s.replace('for(int i=0;i<ng;i++){int t=run','if(k%'+str(step)+'!='+str(k)+')continue;for(int i=0;i<ng;i++){int t=run');s=s.replace('true 31-to-31 regular triangle cap','true 31-to-31 regular pentagon cap, all twelve lateral equality masks');a=s.index(' for(int rd=0;');s=s[:a]+''' if(count_if(C.begin(),C.end(),[](int a){return pc(a)<=3;})==6){for(int u:{'''+','.join(map(str,fs[0]))+'''})for(int i=0;i<31;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);}
'''+s[a:];p=O/f'p8_31_{k}.cpp';e=O/f'p8_31_{k}';p.write_text(s);subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,O/'pent8_31.dat','x'],check=True)
def larger(k,step):
 s=(h/'facet_puncture_pent7_independent.cpp').read_text().replace('if(id%2!=atoi(av[3]))','if(id%'+str(step)+'!=atoi(av[3]))').replace('if(yes)op++;','if(yes){op++;cout<<"OPEN "<<tag<<endl;}');p=O/f'p8_32_{k}.cpp';e=O/f'p8_32_{k}';p.write_text(s);subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,O/'p8slack.dat',str(sum(1<<v for v in fs[0])),str(k)],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:pre()
 else:(n31 if sys.argv[1]=='31'else larger)(*map(int,sys.argv[2:]))
