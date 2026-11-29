"""Positive/negative correctness controls for exact quota search and the difference between ordinary and refined covers. Independently brute force all 11-subsets on small weighted test families."""
from itertools import combinations
import random,subprocess
from io import StringIO
def run(ne,den,w,R,bad):
 f=StringIO();print(ne,len(R),den,file=f)
 for i,z in enumerate(w):
  B=[j for j in range(i)if (i,j)in bad];print(z,len(B),*B,file=f)
 for r in R:print(len(r),*sorted(r),file=f)
 def brute(refine):
  for S in combinations(range(len(R)),11):
   ct=[sum(i in R[r]for r in S)for i in range(ne)]
   if not all(ct):continue
   if refine and any(ct[i]==ct[j]==1 and any({i,j}<=R[r]for r in S)for i,j in bad):continue
   return True
  return False
 for refine in [False,True]:
  ans=subprocess.run(['/tmp/ico_gquota','0','refined'if refine else 'ordinary'],input=f.getvalue(),text=True,capture_output=True,check=True);out=ans.stdout.split()[0];assert (out=='SUPPORT')==brute(refine)and out!='OPEN/TIMEOUT'
def main():
 run(11,1,[1]*11,[{i}for i in range(11)],set())
 run(12,10,[9]*12,[{i}for i in range(12)],set())
 run(13,1,[1]*11+[0,0],[{0,11,12},*[{i}for i in range(1,11)]],{(12,11)})
 G=random.Random(20261128)
 for k in range(20):
  n=16;w=[1]*11+[0]*5;A=[{i}|{v for v in range(11,n)if G.randrange(2)}for i in range(11)];A+= [{G.randrange(11)}|{v for v in range(11,n)if G.randrange(2)}for i in range(3)]
  B={(i,j)for i in range(n)for j in range(i)if G.randrange(25)==0};run(n,1,w,A,B)
 print('PASS both modes exactly match independent brute force on all 23 controls; strictly private-pair and feasible-width examples included.')
if __name__=='__main__':main()
