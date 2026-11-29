"""Seven projective directions on P-shore for removed pentagonal row. Entire ten-slot relaxation yields h=6 and at most 32 circuits. Select 30 actual native representatives, leaving at most 2 extra arbitrary circuits. Keep real preimage face intersections only on these 30 selected lifts; omitted circuit is never asserted to be zero in any target facet. Exactly six protected true failures forces all six h<=3 circuit slots to be selected and assigned to non-incident native vertices.
"""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import subprocess,sys,os
from refined_cnf import load
from reflection_search import fs
O=Path('/tmp/ico_punc9');h=Path(__file__).resolve().parent;D=h/'puncture10'
def cs(m,ci,sign):
 q=list(map(int,(O/f'lowm{m}.dat').read_text().splitlines()[ci].split()[1:]));A={p:v*(-1)**sum(p[a]>p[b]for a in range(3)for b in range(a+1,3))for t,v in zip(combinations(range(m),3),q)for p in permutations(t)};L=[(k//2,1-2*(k%2))for k,x in enumerate(sign)for _ in range(ord(x)-97)];assert len(L)==10
 def det(i,j,k):return A.get(tuple(L[t][0]for t in(i,j,k)),0)*L[i][1]*L[j][1]*L[k][1]
 C=[1<<i|1<<j for i,j in combinations(range(10),2)if L[i][0]==L[j][0]and L[i][1]!=L[j][1]]
 for i,j,k in combinations(range(10),3):
  if len({L[i][0],L[j][0],L[k][0]})<3:continue
  d=det(i,j,k);t=(1<<i)|(1<<j)|(1<<k)
  if not d:
   g=next(l for l in range(10)if det(i,j,l))
   if det(i,j,g)==det(j,k,g)==det(k,i,g):C.append(t)
  else:
   for l in range(k+1,10):
    if det(j,k,l)==-d==det(k,i,l)==det(i,j,l):C.append(t|1<<l)
 return tuple(sorted(C))
def prep():
 R=[];cases=[];F=fs[0];assert len(F)==5;sel=[sum(1<<j for j in f)for i,f in enumerate(fs)if i>0];seen=set()
 for l in(O/'lowres7_6.dat').open():
  m,ci,di,h,N,z=l.split();C=cs(int(m),int(ci),z);assert len(C)==int(N)and sum(r.bit_count()<=3 for r in C)==int(h)==6
  if C in seen:continue
  seen.add(C);cases.append(C)
  for rem in combinations([i for i,r in enumerate(C)if r.bit_count()==4],len(C)-30):
   seq=[r for i,r in enumerate(C)if i not in rem];R.append(' '.join(map(str,[len(R),*seq])))
 hdr=['1',str(len(sel))+' '+' '.join(map(str,sel))];(O/'pent7_domains.dat').write_text('\n'.join(hdr+[str(len(R))]+R)+'\n');print('PASS seven-direction raw/unique/source-mask pattern count',len((O/'lowres7_6.dat').read_text().splitlines()),len(cases),len(R),'extra slots kept completely free, all genuine short vertices protected',flush=True)
 return len(R)
def run(k,step):
 s=(h/'facet_puncture_reverse_flags.cpp').read_text().replace('(1u<<31)-1','(1u<<30)-1').replace('int pre[31]','int pre[30]').replace('pre+31','pre+30').replace('vector<int>C(31)','vector<int>C(30)').replace('i<31','i<30').replace('inc(31)','inc(30)').replace('dom(31,all)','dom(30,all)').replace('next(31)','next(30)').replace('int u=30;','int u=29;');a=s.index(' for(int rd=0;');s=s[:a]+''' for(int u:{'''+','.join(map(str,fs[0]))+'''})for(int i=0;i<30;i++)if(pc(C[i])<4)dom[u]&=~(1u<<i);
'''+s[a:];s=s.replace('for(int i=0;i<ng;i++){int t=run','if(k%'+str(step)+'!='+str(k)+')continue;for(int i=0;i<ng;i++){int t=run');s=s.replace('true 31-to-31 regular triangle cap','chosen 30 true native marks, omitted pentagon; other circuit images unspecified');p=O/f'pent7{k}.cpp';e=O/f'pent7_{k}';p.write_text(s);subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,O/'pent7_domains.dat','unused'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 else:run(*map(int,sys.argv[1:]))
