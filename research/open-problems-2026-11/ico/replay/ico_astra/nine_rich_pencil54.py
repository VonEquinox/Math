from pathlib import Path
from itertools import combinations
import subprocess,sys
h=Path(__file__).resolve().parent;D=h/'nine_54pencil';D.mkdir(exist_ok=True)
def det(a,b,c):return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])for i in range(3))
def patterns(m,n):
 if m==n==0:yield ();return
 for a,b in[(1,0),(0,1),(1,1)]:
  if a<=m and b<=n:
   for t in patterns(m-a,n-b):yield ((a,b),)+t
def main():
 src=open(D/'charts.dat','w');co=open(D/'coords.dat','w');tr=list(combinations(range(9),3))
 for i,w in enumerate(patterns(4,3)):
  X=[(j*j+3*j+2,1,0)for j,(a,b)in enumerate(w)if a];Y=[(-j*j-3*j-2,0,1)for j,(a,b)in reversed(list(enumerate(w)))if b];g=X+Y+[(0,-1,-1),(1,0,0)]
  q=[(v>0)-(v<0)for p in tr for v in [det(*(g[k]for k in p))]];src.write(' '.join(map(str,[i,0,q.count(0),2,*q]))+'\n');co.write(' '.join(str(x)for p in g for x in p)+'\n')
 assert i==128;src.close();co.close();print('PASS direct full Delannoy signed charts of a 5-point and 4-point rich line meeting in a native source (three possible extra tying triples allowed),',i+1)
if __name__=='__main__':main()
