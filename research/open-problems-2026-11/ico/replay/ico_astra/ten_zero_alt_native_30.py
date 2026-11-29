from pathlib import Path
from itertools import combinations,permutations
import subprocess
h=Path(__file__).resolve().parent;D=h/'ten_zero'
def main():
 rows=[];gen=[]
 for idx,l in enumerate((D/'alt_survive.dat').open()):
  t=list(map(int,l.split()));typ,ci,f,hs,N=t[:5];assert N==30;sg=[1-2*(f>>i&1)for i in range(10)]
  q={};I=[]
  for s,T in zip(t[5:],combinations(range(10),3)):
   if s:I.append(sum(1<<i for i in T))
   for p in permutations(T):q[p]=s*(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
  C=[1]
  def v(i,j,k):return q.get((i,j,k),0)*sg[i]*sg[j]*sg[k]
  for i,j,k in combinations(range(10),3):
   T=(1<<(i+1))+(1<<(j+1))+(1<<(k+1));s=v(i,j,k)
   if not s:
    g=next(x for x in range(10)if v(i,j,x));a,b,c=v(i,j,g),v(j,k,g),v(k,i,g)
    if a==b==c:C.append(T)
   else:
    for m in range(k+1,10):
     if -s==v(j,k,m)==-v(i,k,m)==v(i,j,m):C.append(T|(1<<(m+1)))
  assert len(C)==len(set(C))==N and sum(s.bit_count()<=3 for s in C)==hs
  rows.append(f'{idx} {ci} 1 '+''.join(('ba'if c>0 else'ab')for c in sg)+f' {N} {hs} '+' '.join(map(str,sorted(C))))
  rank=[3 if any(not(m&~x)for m in I)else min(2,x.bit_count())for x in range(1024)];gen.extend([f'tenZ_{idx} {N} '+' '.join(map(str,sorted(C,key=lambda a:(a.bit_count(),a))))+' 0','0',' '.join(map(str,[-1,*range(10),*rank]))])
 assert len(rows)==49;(D/'alt_circuits.dat').write_text('\n'.join(rows)+'\n')
 p=Path('/tmp/ico_gall30.dat').read_text().splitlines();p=p[:3+int(p[2])];(D/'alt_full_input.dat').write_text('\n'.join(p+[str(len(rows))]+gen)+'\n')
 e='/tmp/ico_10zlink';subprocess.run(['g++','-O3','-std=c++17',h/'eight_medial30.cpp','-o',e],check=True);subprocess.run([e,D/'alt_circuits.dat',D/'alt_link.dat'],check=True);print('PASS direct literal q-minors expand to 49 alternate full rank/circuit dictionaries (including duplicates) with 30 actual slots; rank and facet-link tests here do not depend on having eight source directions.',flush=True)
if __name__=='__main__':main()
