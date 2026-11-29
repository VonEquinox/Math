from ten_nine_real_native import *
import math
def setup():
 R=json.load(gzip.open(P/'native.gz','rt'));pending=summary()
 with(P/'native_star.dat').open('w')as f:
  for i,h,n,template,*_ in R:
   if i not in pending:continue
   c=list(map(int,template[0].split()[1:1+n]));assert len(c)==n
   print(i,0,0,0,'ten9',n,h,*c,file=f)
def complete():
 R=json.load(gzip.open(P/'native.gz','rt'));Q={i:(h,n)for i,h,n,*_ in R};ret=set()
 for f in P.glob('nativeStar_*.log'):
  for l in f.open():
   u=l.split()
   if len(u)<8 or u[0]!='finished'or u[-1]!='NONE':continue
   i=int(u[1]);n=int(u[3]);assert n==Q[i][1];h=Q[i][0];assert int(u[7])==sum(math.comb(h,k)*math.comb(n-h,n-30-k)for k in range(min(h-11,n-30)+1));ret.add(i)
 return ret
if __name__=='__main__':setup()
