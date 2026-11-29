"""Independent exhaustive UF-sign assignment oracle. Check structured triple proof filters cannot erase a real adverse assignment. All active + exactly one full column ⇒ exact, apart from stated fail-open branch for all-zero anchor and prescribed pivot set."""
from pathlib import Path
from itertools import combinations
import subprocess as sp, random,time
from three_sign_profile import counterexample
from fractions import Fraction as F
from three_row_helly import tryaxis,dec
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work')
rng=random.Random(896722);lines=[];expect=[];tight=[];nAssign=exactNum=0
def adverse(G,E,full):
 if E==7:return counterexample(G)
 # Restrict the allowable interior target of a dependence; pure equality between any two still contracts.
 if not all(any(x>0 for x in row)for row in G):return None
 if full<0:return None
 P=[i for i in range(3)if G[i][full]==1]
 if len(P)==0:return None # implementation explicitly fails open here
 if len(P)==1:return counterexample(G)
 G=[v[:]for v in G]
 def w(i,k,s,t):return [j for j in range(len(G[0]))if j!=full and(G[i][j],G[k][j])==(s,t)]
 if len(P)==2:
  k,l=P;h=3-k-l
  for i,t in [(k,l),(l,k)]:
   if E>>i&1:continue
   for j in w(i,t,1,0)+w(i,t,1,1):
    if G[t][j]>0:G[i][j]=4
    return G
  return counterexample(G)
 clean={i for i in range(3)if E>>i&1 and not any(w(i,k,0,1)for k in range(3)if k!=i)}
 for i,k in combinations(range(3),2):
  pp=w(i,k,1,1)
  if not pp and not w(i,k,0,1)and not w(i,k,1,0):return None
  if len(pp)<(i in clean)+(k in clean):return None
  if i in clean:G[k][pp[0]]=4
  if k in clean:G[i][pp[-1]]=4
  if pp and i not in clean and k not in clean:G[i][pp[0]]=4
 return G
def actually_bad(G,E):
 n=len(G[0]);J=list(range(n))
 if not all(any(x>0 for x in row)for row in G):return False
 for i,k in combinations(range(3),2):
  V=[(G[i][j],G[k][j])for j in J if min(G[i][j],G[k][j])>=0]
  ratios={F(a,b)for a,b in V if a>0 and b>0}
  if len(ratios)<=1 and all((a==0)==(b==0)for a,b in V):return False
 return not any(tryaxis(G,J,i)is not None for i in range(3)if E>>i&1)
for it in range(840):
 q=rng.randrange(3,11);ng=rng.randrange(1,6);rows=[[0]*q for _ in range(3)];full=0 if it%5 else -1
 for j in range(q):
  skip=-1 if j==full else rng.randrange(3)
  for i in range(3):
   if skip==i or (j!=full and rng.random()<.18):continue
   rows[i][j]=2*rng.randrange(ng+1)+rng.randrange(2)+1
 E=rng.randrange(1,8)if full>=0 else 7
 true=False;allactive=True;loose=False
 for v in range(1<<ng):
  nAssign+=1
  G=[[-1 if d==0 else ((v>>((d-1)//2-1)&1)if(d-1)//2 else 0)^((d-1)&1)for d in row]for row in rows]
  if not all(any(x>0 for x in z)for z in G):allactive=False
  if full>=0 and not any(G[i][full]for i in range(3))and E!=7:loose=True
  Y=adverse(G,E,full)
  if Y is not None:
   true=True
   if it%18==0 and full>=0:
    assert actually_bad(Y,E),(G,Y,E);exactNum+=1
 lines.append(str(q)+' '+str(E)+' '+' '.join(str(d)for row in rows for d in row));expect.append(true);tight.append(allactive and not loose)
while not (D/'r8_three_local_ufqa').is_file():time.sleep(2)
a=sp.run([str(D/'r8_three_local_ufqa')],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
b=list(map(int,a.stdout.split()));assert len(b)==len(expect)
for i,(v,c,x)in enumerate(zip(b,expect,tight)):assert (v or not c) and(not x or (bool(v)==c)),(i,lines[i],v,c,x)
print('PASS native partial-UF rows',len(b),'explicit complete sign lifts',nAssign,'actual adverse',sum(expect),'native fail-open',sum(b)-sum(expect),'exact-active universal equivalences',sum(tight),'independent filtered cone checks',exactNum)
